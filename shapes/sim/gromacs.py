"""The GROMACS backend - first concrete `Engine` for `shapes.sim`.

This module defines `GromacsEngine`, which implements the coarse `Engine` protocol
(`setup_equil`, `count_residues`) and **also exposes** the fine-grained `gmx` primitives
it is composed of (`add_ions`, `normalize_ion_names`, `solvate`,
`normalize_solvent_names`) for the power-user `gmx-add-ions-solv` CLI. `setup_equil()` is
a *composition of those same public primitives* - one implementation called two ways -
run in a private workdir so no `#*`/`-bak*` backup litter escapes.

It satisfies `Engine` structurally (no `(Engine)` base). Only this backend needs `gmx`
on PATH; the `_includes` / `normalize_*` / `_render_top` logic is pure and runs without
it.

Usage
-----
Typical usage example:

    engine = GromacsEngine()
    arts = engine.setup_equil(structure, molecules, ions, solvent,
                              forcefield=None, title=title,
                              outdir="equil", basename=basename)
"""

import os
import shutil
import subprocess
import tempfile
from collections.abc import Callable
from pathlib import Path

from shapes.ioports.iogro import groFile

from shapes.sim.data import ComponentData, IonData, SolventData

# Solvent residue/atom name conventions, keyed by water model. gmx solvate emits the
# generic SOL/OW/HW1/HW2; the engine renames to the model convention.
_SOLVENT_MAPS = {
    "TIP3": {"resname": "TIP3", "atoms": {"OW": "OH2", "HW1": "H1", "HW2": "H2"}},
    "SPC":  {"resname": "SPC",  "atoms": {}},
    "SPCE": {"resname": "SPCE", "atoms": {}},
}


def _is_bare_name(box: str | Path) -> bool:
    """Tell whether a solvent box is a bare share-dir name rather than a path.

    Parameters
    ----------
    box : str | Path
        The ``-cs`` solvent seed.

    Returns
    -------
    bool
        True if `box` is a bare name (no path separator and not an existing file), so
        `gmx` should resolve it from its share dir; False if it is a real path.
    """
    if isinstance(box, Path):
        return False
    return os.sep not in str(box) and not Path(str(box)).exists()


class GromacsEngine:
    """GROMACS `Engine`: subprocess `gmx`, ``.gro``/``.top``/``.itp``.

    Implements the coarse `Engine` protocol and additionally exposes the fine-grained
    `gmx` primitives it is composed of, for the power-user CLI. `setup_equil()` runs
    those primitives in a private temporary directory; the standalone primitives run in
    the engine's `workdir`.
    """

    def __init__(self, gmx: str = "gmx", workdir: str | Path | None = None) -> None:
        """Configure the backend.

        Parameters
        ----------
        gmx : str, default="gmx"
            The `gmx` executable name / path.
        workdir : str | Path | None, default=None, optional
            Default working directory for the standalone primitives (the CLI).
            `setup_equil` ignores this and always uses a private temporary directory.
        """
        self._gmx = gmx
        self._workdir = Path(workdir) if workdir is not None else Path(".")

    # ── Engine protocol ──

    def setup_equil(self, structure: str | Path,
                    molecules: list[tuple[ComponentData, int]],
                    ions: dict[str, tuple[IonData, int]],
                    solvent: SolventData, *,
                    forcefield: Path | None,
                    title: str,
                    outdir: str | Path,
                    basename: str) -> dict[str, Path]:
        """Realise the whole solvated, ionized system in a private workdir.

        Composed of the public primitives (not a private copy): per-ion `add_ions` ->
        `normalize_ion_names`, then `solvate` -> `normalize_solvent_names`, then
        `_includes` + `_render_top`. Writes ``<basename>.gro``/``.top`` to `outdir`.

        Parameters
        ----------
        structure : str | Path
            Bare-solute coordinates from `shape`.
        molecules : list[tuple[ComponentData, int]]
            Ordered components paired with their molecule counts.
        ions : dict[str, tuple[IonData, int]]
            Resname -> (ion, total count), counter-ions and salt already merged.
        solvent : SolventData
            The solvent to add.
        forcefield : Path | None
            Deferred force-field include (the fixed ``toppar/forcefield.itp`` line is
            always emitted; this argument is reserved for Analysis).
        title : str
            The ``[ system ]`` title.
        outdir : str | Path
            Output directory for the artifact pair.
        basename : str
            Base name for the output files.

        Returns
        -------
        dict[str, Path]
            Mapping with ``"coordinates"`` and ``"topology"`` keys, the written
            ``<basename>.gro`` and ``<basename>.top``.
        """
        self._require_gmx()
        outdir = Path(outdir).resolve()
        outdir.mkdir(parents=True, exist_ok=True)

        # compose the #include block up front: presence-checks each source .itp and
        # dedups by resname BEFORE any gmx is run, so a missing source fails fast
        includes = self._includes(molecules, ions, solvent)

        with tempfile.TemporaryDirectory(prefix="shapes-sim-") as tmp:
            wd = Path(tmp)
            current = Path(structure).resolve()
            for resname, (ion, count) in ions.items():
                if count <= 0:
                    continue
                current = self.add_ions(current, ion.ion_config, count, workdir=wd)
                self.normalize_ion_names(current, ions=[resname])
            current = self.solvate(current, solvent.solvent_box, workdir=wd)
            self.normalize_solvent_names(current, model=solvent.resname)

            # the [ molecules ] table grouped from the REAL output coordinates (§5.4)
            table = [(c.resname, self.count_residues(current, c.resname)) for c, _ in molecules]
            table += [(rn, self.count_residues(current, rn)) for rn in ions]
            table.append((solvent.resname, self.count_residues(current, solvent.resname)))

            coordinates = outdir / f"{basename}.gro"
            topology = outdir / f"{basename}.top"
            shutil.copyfile(current, coordinates)
            topology.write_text(self._render_top(includes, title, table))

        return {"coordinates": coordinates, "topology": topology}

    def count_residues(self, coordinates: str | Path, resname: str) -> int:
        """Count molecules of `resname` in a ``.gro`` (the neutral verify primitive).

        Parameters
        ----------
        coordinates : str | Path
            The coordinate file to read.
        resname : str
            The residue species to count.

        Returns
        -------
        int
            The exact molecule count of that species.
        """
        return groFile(str(Path(coordinates).resolve())).count_residues(resname)

    # ── fine-grained gmx primitives (NOT in the Engine protocol; used by the CLI) ──

    def add_ions(self, structure: str | Path, ion_config: str | Path, n_ions: int, *,
                 out: str | None = None, workdir: str | Path | None = None) -> Path:
        """Insert one ion species (`gmx insert-molecules`), then verify the count.

        Reads the result back and raises on a shortfall instead of the bash's silent
        `-try` behaviour.

        Parameters
        ----------
        structure : str | Path
            The configuration to insert into.
        ion_config : str | Path
            The single-ion template ``.gro`` (the ``-ci`` seed); its residue name is the
            species being counted.
        n_ions : int
            The number of ions to insert.
        out : str | None, default=None, optional
            Output file name (within `workdir`); defaults to
            ``<structure stem>-ions<n_ions>.gro``.
        workdir : str | Path | None, default=None, optional
            Working directory for the `gmx` call; defaults to the engine's `workdir`.

        Returns
        -------
        Path
            The output coordinate file.

        Raises
        ------
        RuntimeError
            If fewer (or more) than `n_ions` were placed.
        """
        self._require_gmx()
        wd = Path(workdir if workdir is not None else self._workdir).resolve()
        structure = Path(structure).resolve()
        ion_config = Path(ion_config).resolve()
        resname = self._sole_resname(ion_config)

        before = self.count_residues(structure, resname)
        out_path = wd / (out or f"{structure.stem}-ions{n_ions}.gro")
        self._run(["insert-molecules", "-f", str(structure), "-ci", str(ion_config),
                   "-o", str(out_path), "-nmol", str(n_ions), "-try", "10"], wd)

        inserted = self.count_residues(out_path, resname) - before
        if inserted != n_ions:
            raise RuntimeError(
                f"insert-molecules added {inserted}/{n_ions} '{resname}' ions "
                f"(the requested number could not be placed)")
        return out_path

    def solvate(self, structure: str | Path, solvent_box: str | Path = "spc216.gro", *,
                out: str | None = None, workdir: str | Path | None = None) -> Path:
        """Fill the structure's box with solvent (`gmx solvate -cp <structure> -cs <box>`).

        Parameters
        ----------
        structure : str | Path
            The configuration to solvate.
        solvent_box : str | Path, default="spc216.gro"
            The ``-cs`` seed (resolved by `gmx` from its share dir for a bare name); an
            explicit path is absolutised.
        out : str | None, default=None, optional
            Output file name (within `workdir`); defaults to ``<structure stem>-w.gro``.
        workdir : str | Path | None, default=None, optional
            Working directory for the `gmx` call; defaults to the engine's `workdir`.

        Returns
        -------
        Path
            The solvated coordinate file.
        """
        self._require_gmx()
        wd = Path(workdir if workdir is not None else self._workdir).resolve()
        structure = Path(structure).resolve()
        cs = str(solvent_box) if _is_bare_name(solvent_box) else str(Path(solvent_box).resolve())
        out_path = wd / (out or f"{structure.stem}-w.gro")
        self._run(["solvate", "-cp", str(structure), "-cs", cs, "-o", str(out_path)], wd)
        return out_path

    def normalize_ion_names(self, gro: str | Path, ions: list[str]) -> Path:
        """Set each ion residue's atom name equal to its resname (residue-aware, no sed).

        Parameters
        ----------
        gro : str | Path
            The coordinate file to rewrite in place.
        ions : list[str]
            Residue names whose single atom should be renamed to the residue name.

        Returns
        -------
        Path
            The rewritten coordinate file.
        """
        wanted = set(ions)

        def rename(resname, aname):
            return resname, (resname if resname in wanted else aname)

        return self._map_atom_lines(Path(gro), rename)

    def normalize_solvent_names(self, gro: str | Path, model: str = "TIP3") -> Path:
        """Rename the generic SOL/OW/HW residues to a water-model convention.

        Parameters
        ----------
        gro : str | Path
            The coordinate file to rewrite in place.
        model : str, default="TIP3"
            The water model. Unknown models fall back to renaming only the residue
            (atom names left untouched).

        Returns
        -------
        Path
            The rewritten coordinate file.
        """
        spec = _SOLVENT_MAPS.get(model, {"resname": model, "atoms": {}})

        def rename(resname, aname):
            if resname == "SOL":
                return spec["resname"], spec["atoms"].get(aname, aname)
            return resname, aname

        return self._map_atom_lines(Path(gro), rename)

    # ── .top #include composition + render (GROMACS-specific; pure) ──

    def _includes(self, molecules: list[tuple[ComponentData, int]],
                  ions: dict[str, tuple[IonData, int]],
                  solvent: SolventData) -> list[Path]:
        """Compose the ``.top`` ``#include`` block: one ``toppar/<name>.itp`` per topology.

        Insertion-ordered (components -> ions -> solvent), deduped by resname with
        ``setdefault`` (keep-first), so a copied/shared `*Data` collapses to one include
        with no raising check. Each source ``.itp`` is presence-checked here
        (GROMACS-specific, hence not in the agnostic `validate()`). The forcefield line
        is emitted by `_render_top`, not here, and is exempt from the presence check.

        Parameters
        ----------
        molecules : list[tuple[ComponentData, int]]
            Ordered components paired with counts.
        ions : dict[str, tuple[IonData, int]]
            Resname -> (ion, count).
        solvent : SolventData
            The solvent.

        Returns
        -------
        list[Path]
            Relative ``toppar/<topfile name>`` include paths, deduped and ordered.

        Raises
        ------
        FileNotFoundError
            If any source ``.itp`` is missing on disk.
        """
        seen: dict[str, Path] = {}
        sources = [c for c, _ in molecules] + [ion for ion, _ in ions.values()] + [solvent]
        for data in sources:
            if data.topfile is None or not Path(data.topfile).exists():
                raise FileNotFoundError(f"missing #include source: {data.topfile}")
            seen.setdefault(data.resname, Path("toppar") / Path(data.topfile).name)
        return list(seen.values())

    def _render_top(self, includes: list[Path], title: str,
                    molecules: list[tuple[str, int]]) -> str:
        """Render the ``.top`` text from the composed includes, title and molecules table.

        Parameters
        ----------
        includes : list[Path]
            The deduped relative include paths (from `_includes`).
        title : str
            The ``[ system ]`` title.
        molecules : list[tuple[str, int]]
            The ``[ molecules ]`` table rows ``(resname, count)``, grouped from the real
            output coordinates.

        Returns
        -------
        str
            The full ``.top`` text (forcefield line always emitted, then the includes,
            then ``[ system ]`` and ``[ molecules ]``).
        """
        lines = [
            "; Combined topology generated by shapes.sim GromacsEngine",
            ";",
            '#include "toppar/forcefield.itp"',                 # always emitted (§6.1)
        ]
        lines += [f'#include "{inc.as_posix()}"' for inc in includes]
        lines += ["", "[ system ]", title, "", "[ molecules ]",
                  "; species   #"]
        lines += [f"{resname:<10} {count}" for resname, count in molecules]
        return "\n".join(lines) + "\n"

    # ── internals ──

    def _require_gmx(self) -> None:
        """Raise if the `gmx` executable is not on PATH.

        Raises
        ------
        RuntimeError
            If `gmx` cannot be found.
        """
        if shutil.which(self._gmx) is None:
            raise RuntimeError(f"'{self._gmx}' not found on PATH - the GROMACS backend needs it")

    def _run(self, args: list[str], workdir: Path) -> None:
        """Run `gmx` with the given arguments in `workdir`.

        Parameters
        ----------
        args : list[str]
            The `gmx` subcommand and its arguments (without the `gmx` prefix).
        workdir : Path
            The working directory to run in (contains backup litter).

        Raises
        ------
        RuntimeError
            If `gmx` exits non-zero; the message carries its stderr.
        """
        try:
            subprocess.run([self._gmx, *args], cwd=str(workdir),
                           check=True, capture_output=True, text=True)
        except subprocess.CalledProcessError as err:
            raise RuntimeError(
                f"gmx {args[0]} failed (exit {err.returncode}):\n{err.stderr}") from err

    def _sole_resname(self, gro: Path) -> str:
        """Return the single residue name of a one-species coordinate file.

        Parameters
        ----------
        gro : Path
            A single-species template (e.g. a single-ion ``.gro``).

        Returns
        -------
        str
            The sole residue name.

        Raises
        ------
        ValueError
            If the file holds zero or more than one species.
        """
        counts = groFile(str(gro)).molecule_counts
        if len(counts) != 1:
            raise ValueError(f"expected a single-species ion template, got {list(counts)}")
        return next(iter(counts))

    @staticmethod
    def _map_atom_lines(path: Path, rename: Callable[[str, str], tuple[str, str]]) -> Path:
        """Rewrite the resname/atomname columns of every atom line via `rename`.

        GRO atom line columns: ``resid[0:5] resname[5:10] atomname[10:15] rest[15:]``.
        Residue-aware (keyed on the parsed resname field) and column-preserving - it
        rewrites only the two name fields and leaves resid / atom number / coords intact.

        Parameters
        ----------
        path : Path
            The coordinate file to rewrite in place.
        rename : Callable[[str, str], tuple[str, str]]
            ``rename(resname, atomname) -> (new_resname, new_atomname)``.

        Returns
        -------
        Path
            The same `path`, rewritten.
        """
        text = path.read_text()
        lines = text.split("\n")
        natoms = int(lines[1])
        for i in range(2, 2 + natoms):
            line = lines[i]
            resname = line[5:10].strip()
            aname = line[10:15].strip()
            new_res, new_aname = rename(resname, aname)
            lines[i] = f"{line[0:5]}{new_res:<5}{new_aname:>5}{line[15:]}"
        path.write_text("\n".join(lines))
        return path

# end of class GromacsEngine
