"""This module defines the `SampleModel` class.

The `SampleModel` class represents a molecular system composed of a structure and the
buffer it is solvated in. It provides functionality to initialize, validate, and
assemble the molecular system for simulation purposes.

Usage
-----
Typical usage example:

    model = SampleModel(structure=my_structure, name="example")
    model.assemble()
"""

import filecmp
import math
from collections.abc import Iterable, Sequence
from functools import partial
from pathlib import Path
from typing import Any

from typeguard import typechecked

from shapes.project.base import BaseAsset
from shapes.project.files.staging import Gromacs, Job, write_topology
from shapes.project.species import Buffer, BufferComponent, Salt
from shapes.project.structure import RingStructure, Structure


class SampleModel(BaseAsset):
    """A molecular system: a structure and the buffer it is solvated in.

    Attributes
    ----------
    CHARGE_TOLERANCE : float, default=1e-6
        Largest charge, in elementary charges, still taken as zero.
    """

    CHARGE_TOLERANCE: float = 1e-6

    @typechecked
    def __init__(
        self,
        structure: Structure | None = None,
        buffer: Buffer | None = None,
        **kwargs: Any,
    ) -> None:
        """Initialize the model with its structure and buffer.

        Parameters
        ----------
        structure : Structure | None, default=None
            The structure to use for the model. None takes a default ``RingStructure``.
        buffer : Buffer | None, default=None
            The solvent and what is dissolved in it. None takes a new, empty buffer:
            no solvent and no components.
        **kwargs : Any
            Keyword arguments of the parent class, such as the name and paths.
        """
        super().__init__(**kwargs)
        self.structure: Structure = structure or RingStructure()
        self.buffer: Buffer = buffer if buffer is not None else Buffer()

    def check_charges(self) -> None:
        """Check that components fit their counter ions and salts are neutral.

        Everything is gone over before anything is raised, so one error names all the
        components, counter ions and salts that don't fit.

        Raises
        ------
        ValueError
            If a charge can't be read, a charged component has no counter ion, a counter
            ion is uncharged, charged with the sign of its component or needed in
            fractions per molecule, or a salt is incomplete or carries a net charge.
        """
        problems: list[str] = []
        for component in self.structure.components:
            ion = component.counter_ion
            try:
                charge = component.charge
                ion_charge = None if ion is None else ion.charge
            except ValueError as err:
                problems.append(str(err))
                continue
            if charge is None:
                problems.append(f"{component.name} has no topology file")
            elif abs(charge) < self.CHARGE_TOLERANCE:
                continue
            elif ion is None:
                problems.append(f"{component.name} ({charge:+g}) has no counter ion")
            elif ion_charge is None:
                problems.append(
                    f"{ion.name}, counter ion of {component.name}, has no topology file"
                )
            elif abs(ion_charge) < self.CHARGE_TOLERANCE or charge * ion_charge > 0:
                problems.append(
                    f"{ion.name} ({ion_charge:+g}) can't neutralise {component.name} ({charge:+g})"
                )
            elif not math.isclose(
                per_molecule := -charge / ion_charge,
                round(per_molecule),
                abs_tol=self.CHARGE_TOLERANCE,
            ):
                problems.append(
                    f"{component.name} ({charge:+g}) can't be neutralised reliably with"
                    f" {ion.name} ({ion_charge:+g}): each molecule needs {per_molecule:g}"
                    f" {ion.name}, and the number of {component.name} molecules the generator"
                    " places varies, so whole ions may leave the system charged"
                )
        for item in self.buffer.components:
            if not isinstance(item, Salt):
                problems.append(
                    f"Buffer component {item.name} ({type(item).__name__}) is not a Salt"
                )
                continue
            try:
                charge = item.charge
            except ValueError as err:
                problems.append(str(err))
                continue
            if charge is None:
                problems.append(f"Salt {item.name} lacks an ion or an ion's topology file")
            elif abs(charge) > self.CHARGE_TOLERANCE:
                problems.append(f"Salt {item.name} carries {charge:+g} per formula unit")
        if problems:
            err_msg = "The charges of the sample model don't balance: " + "; ".join(problems)
            raise ValueError(err_msg)

    def topology_files(self) -> tuple[Path, ...]:
        """List the ``.itp`` files the model's topology includes, one per name.

        They come from the components, their counter ions, the salts' ions and the
        solvent, in that order. A species without one is skipped.

        Returns
        -------
        tuple[Path, ...]
            The files, in the order their names first appear.

        Raises
        ------
        ValueError
            If two files with different contents share a name.
        """
        species = [
            *(item for component in self.structure.components
              for item in (component, component.counter_ion)),
            *(
                ion
                for salt in self.buffer.components
                if isinstance(salt, Salt)
                for ion in (salt.cation, salt.anion)
            ),
            self.buffer.solvent,
        ]
        files: dict[str, Path] = {}
        clashes: list[str] = []
        for item in species:
            path = None if item is None else item.topology_file_path
            if path is None:
                continue
            kept = files.setdefault(path.name, path)
            if kept != path and not filecmp.cmp(kept, path, shallow=False):
                clashes.append(f"{kept} and {path}")
        if clashes:
            err_msg = "Different topology files share a name: " + "; ".join(clashes)
            raise ValueError(err_msg)
        return tuple(files.values())

    @staticmethod
    def ion_batches(
        counter_ions: Iterable[tuple[str, str, int]],
        salts: Iterable[tuple[str, int, str, int, float]],
        molecules: Sequence[tuple[str, int]],
        volume_nm3: float,
    ) -> list[tuple[str, int]]:
        """Count the ions to insert into a generated structure, batch by batch.

        Counter ions follow the molecule counts, salts the box volume. The batches of
        one ion come one after another, and empty batches are left out.

        Parameters
        ----------
        counter_ions : Iterable[tuple[str, str, int]]
            Per component with a counter ion: its name, the ion's name and the ions
            each molecule needs.
        salts : Iterable[tuple[str, int, str, int, float]]
            Per salt: the cation's name and count per formula unit, the anion's name
            and count, and the concentration in mol/L.
        molecules : Sequence[tuple[str, int]]
            The generated structure's molecule counts, as ``Structure.generate`` returns.
        volume_nm3 : float
            The box volume, in nm³.

        Returns
        -------
        list[tuple[str, int]]
            The ion name and count of each batch, in the order to insert them.
        """
        batches: list[tuple[str, int]] = []
        for component, ion, per_molecule in counter_ions:
            placed = sum(count for name, count in molecules if name == component)
            batches.append((ion, placed * per_molecule))
        for cation, cation_count, anion, anion_count, concentration in salts:
            units = BufferComponent.formula_units(concentration, volume_nm3)
            batches += [(cation, units * cation_count), (anion, units * anion_count)]
        first_seen = [ion for ion, _ in batches]
        return sorted(
            ((ion, count) for ion, count in batches if count > 0),
            key=lambda batch: first_seen.index(batch[0]),
        )

    def _build_arguments(self) -> dict[str, Any]:
        """Check the additions to the structure and return them as plain values.

        A neutral component's counter ion inserts nothing and is left out. With nothing
        to add, no further checks run and ``gmx`` isn't needed.

        Returns
        -------
        dict[str, Any]
            ``_build``'s arguments, all but the recipe, the output and the log.

        Raises
        ------
        ValueError
            If a component or the solvent holds no ``.itp`` file, an ion to insert holds
            no ``.gro`` file, or ``gmx`` is needed but can't be used.
        """
        components = self.structure.components
        salts = list(self.buffer.components)
        if salts or any(component.counter_ion is not None for component in components):
            self.check_charges()
        charged = [
            (component, component.counter_ion)
            for component in components
            if component.counter_ion is not None
            and abs(component.charge) >= self.CHARGE_TOLERANCE
        ]
        counter_ions = [
            (component.name, ion.name, round(-component.charge / ion.charge))
            for component, ion in charged
        ]
        salt_values = [
            (salt.cation.name, salt.cation_count, salt.anion.name, salt.anion_count,
             salt.concentration)
            for salt in salts
        ]
        solvent = self.buffer.solvent is not None
        itp_names: list[str] = []
        seeds: dict[str, Path | None] = {}
        gmx = ""
        if counter_ions or salt_values or solvent:
            itp_names = [path.name for path in self.topology_files()]
            placed = list(components)
            if solvent:
                placed.append(self.buffer.solvent)
            without_itp = [item.name for item in placed if item.topology_file_path is None]
            if without_itp:
                err_msg = (
                    f"These species hold no .itp file for the topology: {', '.join(without_itp)}"
                )
                raise ValueError(err_msg)
            ions = [ion for _, ion in charged]
            ions += [ion for salt in salts for ion in (salt.cation, salt.anion)]
            seeds = {ion.name: ion.structure_file_path for ion in ions}
            missing = [name for name, seed in seeds.items() if seed is None]
            if missing:
                err_msg = f"These ions hold no .gro file to insert: {', '.join(missing)}"
                raise ValueError(err_msg)
            config = self._manager.config
            if config.gmx_problem is not None:
                err_msg = (
                    "Adding counter ions, salts or a solvent needs GROMACS, which can't be"
                    f" used: {config.gmx_problem}"
                )
                raise ValueError(err_msg)
            gmx = config.gmx_executable
        return {
            "counter_ions": counter_ions,
            "salts": salt_values,
            "solvent": solvent,
            "seeds": seeds,
            "itp_names": itp_names,
            "title": self.name,
            "gmx": gmx,
        }

    @staticmethod
    def _build(
        job: Job,
        recipe: dict[str, Any],
        counter_ions: list[tuple[str, str, int]],
        salts: list[tuple[str, int, str, int, float]],
        solvent: bool,
        seeds: dict[str, Path],
        itp_names: list[str],
        title: str,
        gmx: str,
    ) -> dict[str, Path | None]:
        """Generate the structure, then add the ions and the solvent with ``gmx``.

        With nothing to add, the generated structure is the model's ``.gro`` and there is
        no ``.top``. Otherwise each step writes a new ``.gro`` into the scratch.

        Parameters
        ----------
        job : Job
            The model's assembly job.
        recipe : dict[str, Any]
            The keyword arguments of ``Structure.generate``, writing ``structure.gro``
            into the scratch.
        counter_ions : list[tuple[str, str, int]]
            Per component with a counter ion to insert: its name, the ion's name and
            the ions each molecule needs.
        salts : list[tuple[str, int, str, int, float]]
            Per salt: the cation's name and count per formula unit, the anion's name
            and count, and the concentration in mol/L.
        solvent : bool
            Whether to fill the box with TIP3 water.
        seeds : dict[str, Path]
            The ``.gro`` file of one molecule of each ion, by the ion's name.
        itp_names : list[str]
            The ``.itp`` file names the topology includes.
        title : str
            The system's title in the topology.
        gmx : str
            The GROMACS program.

        Returns
        -------
        dict[str, Path | None]
            The model's ``.gro`` and ``.top`` in the scratch, by suffix.

        Raises
        ------
        ValueError
            If ions are set up but none come out for the generated structure, and no
            solvent is set up either.
        """
        molecules, volume = job.call_in_child(Structure.generate, **recipe)
        gro = job.scratch / "structure.gro"
        if not (counter_ions or salts or solvent):
            return {".gro": gro, ".top": None}
        batches = SampleModel.ion_batches(counter_ions, salts, molecules, volume)
        if not (batches or solvent):
            err_msg = (
                "The counter ions and salts come to no ions in the generated structure,"
                " and no solvent is set up, so there is nothing to add"
            )
            raise ValueError(err_msg)
        gromacs = Gromacs(job, gmx)
        for step, (ion, count) in enumerate(batches, start=1):
            output = job.scratch / f"ions{step}.gro"
            gromacs.insert_molecules(gro, seeds[ion], count, output)
            gro = output
        entries = [*molecules, *batches]
        if solvent:
            output = job.scratch / "solvated.gro"
            entries.append(gromacs.solvate(gro, output))
            gro = output
        top = job.scratch / "model.top"
        write_topology(top, itp_names, entries, title)
        return {".gro": gro, ".top": top}

    def assemble(self, *, background: bool = False) -> None:
        """Generate the structure, then add the ions and the solvent.

        The job logs to ``assembly.log`` and works in ``assembly.tmp/``, kept after a
        failure. In the background, read ``files_locked`` until False, then ``job.error``.

        Parameters
        ----------
        background : bool, default=False
            Run in the background and return at once, instead of blocking.
        """
        self.check_files_unlocked()
        arguments = self._build_arguments()
        previous_paths = self.paths
        job = Job(self, "assembly")
        try:
            arguments["recipe"] = self.structure.recipe(job.scratch / "structure.gro")
        except BaseException:
            self._manager.delete_dir(job.scratch)
            self.paths = previous_paths
            job.log.unlink(missing_ok=True)
            raise
        self._job = job
        self._job.start(partial(SampleModel._build, **arguments), background=background)
