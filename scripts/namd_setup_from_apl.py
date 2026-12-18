#!/usr/bin/env python3
"""
This script turns an area-per-lipid (APL) recommendation file, as produced by a
reflectometry fitting workflow, into ready-to-run Shapespyer/NAMD setup inputs -
one self-contained directory per recommended APL.

The link between the two sides is the lattice spacing: 'shape' places lipids on a
square grid of spacing 'dmin' (nm) and sets the XY box to (dmin * nside), so the
area per lipid is exactly dmin^2, i.e. dmin = sqrt(APL) / 10 for APL in A^2.

The script only writes inputs - it does not run 'shape' or NAMD. Each generated
directory holds a validated '<config>.inp.yaml' for 'shape' and a 'run_setup.sh'
carrying the full preparation chain (shape -> namd-setup-psf -> namd-solvate ->
namd-setup-psf -> namd-setup-equil).

Usage:
    namd-setup-from-apl -r <recommendations> -t <template> [options]
    namd-setup-from-apl (-h | --help)

Options:
    -h --help                    Show this screen.
    -r --rec <recommendations>   Input APL recommendations JSON (schema_version 1)
    -t --template <template>     Single-molecule template file for 'shape' (.pdb/.gro)
    --resname <resname>          Residue name of the lipid [default: DSPC]
    -o --outdir <outdir>         Root directory for the setups [default: namd_from_apl]
    --pressures <pressures>      Comma-separated subset of pressures (default: all)
    --nside <nside>              Lattice sites per side -> nside^2 lipids per layer [default: 10]
    --zsep <zsep>                Separation between the two monolayers (nm) [default: 2.0]
    --sbuff <sbuff>              Solvation buffer passed to 'shape' [default: 1.0]
    --zlayer <zlayer>            Water slab thickness for namd-solvate (Angstrom) [default: 20.0]
    --saltconc <saltconc>        Salt concentration in mM/L; 0.0 only neutralises [default: 0.0]
    --cation <cation>            Species of salt cations [default: NA]
    --anion <anion>              Species of salt anions [default: CL]
    --temp <temperature>         Temperature for the NAMD runs (Kelvin) [default: 300]
    --steps_min <steps1>         Minimisation steps [default: 10000]
    --steps_equil <steps2>       Equilibration steps [default: 1000000]
    --steps_prod <steps3>        Production steps [default: 10000000]
    --constant_area <yes|no>     NAMD useConstantArea setting [default: yes]
    --toppar <toppar>            CHARMM 'toppar' directory to link into each setup
                                 [default: the bench/NAMD/toppar set shipped with Shapespyer]
    --namd_templates <dir>       Directory with min/equil/prod_template.conf to link in
                                 [default: the bench/NAMD/inp set shipped with Shapespyer]
    --force                      Overwrite existing setup directories
"""

# This software is provided under The Modified BSD-3-Clause License
# (Consistent with Python 3 licenses). Refer to and abide by the Copyright
# detailed in LICENSE file found in the root directory of the library!

##################################################
#                                                #
#  Shapespyer - soft matter structure generator  #
#                                                #
#  Author: Dr Andrey Brukhno (c) 2020 - 2025     #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#  Contrib: Dr Valeria Losasso (c) 2024 - 2025   #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#                                                #
##################################################

__author__ = "Valeria Losasso"
__version__ = "0.2.3 (Beta)"

import argparse
import json
import logging
import math
import os
import shutil
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from typing import Any

# VL: The following imports only work upon installing Shapespyer:
# pip3 install $PATH_TO_shapespyer
from shapes.basics.input import InputParser
from shapes.basics.options import OptionsSerDes
from shapes.basics.utils import LogConfiguration, WriterHandler

logger = logging.getLogger("__main__")

# VL: the only schema of the recommendation artifact understood here
SCHEMA_VERSION = 1

# VL: decimals kept for dmin (nm); 1e-6 nm distorts the APL by ~1e-4 A^2 only
DMIN_DECIMALS = 6

# VL: NAMD configuration templates expected by namd-setup-equil
NAMD_TEMPLATES = ("min_template.conf", "equil_template.conf", "prod_template.conf")

# VL: force field and NAMD templates used when --toppar / --namd_templates are not
# given. Every step of the chain after 'shape' needs them: namd-setup-psf reads
# toppar/top_all36_{lipid,water_ions,cgenff}.rtf, namd-solvate reads
# toppar/singlewat.pdb, and the templates point at toppar/par_all36_lipid.prm and
# friends - the bench set holds exactly those files. They are resolved from this
# file so that a source checkout works out of the box; note that 'bench' is not
# part of the installed wheel, so an installed-only Shapespyer still needs the
# options to be given explicitly.
REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_TOPPAR = REPO_ROOT / "bench" / "NAMD" / "toppar"
DEFAULT_NAMD_TEMPLATES = REPO_ROOT / "bench" / "NAMD" / "inp"


def _portable_path(path: Path, root_dir: Path) -> str:
    """Return a repository- or setup-relative POSIX path without leaking host roots."""
    resolved = path.resolve()
    resolved_repo = REPO_ROOT.resolve()
    if resolved.is_relative_to(resolved_repo):
        return f"${{REPO_ROOT}}/{resolved.relative_to(resolved_repo).as_posix()}"
    try:
        return Path(os.path.relpath(resolved, start=root_dir.resolve())).as_posix()
    except ValueError:
        return resolved.name


def parse_args() -> argparse.Namespace:
    """
    Parse the command-line arguments.

    Returns
    -------
    argparse.Namespace
        The parsed arguments
    """
    parser = argparse.ArgumentParser(
        prog="namd-setup-from-apl",
        description=(
            "Convert APL recommendations into per-APL Shapespyer/NAMD setup inputs."
        ),
    )
    parser.add_argument("-r", "--rec", dest="rec", required=True,
                        help="Input APL recommendations JSON (schema_version 1)")
    parser.add_argument("-t", "--template", dest="template", required=True,
                        help="Single-molecule template file for 'shape' (.pdb/.gro)")
    parser.add_argument("--resname", dest="resname", default="DSPC",
                        help="Residue name of the lipid [default: DSPC]")
    parser.add_argument("-o", "--outdir", dest="outdir", default="namd_from_apl",
                        help="Root directory for the setups [default: namd_from_apl]")
    parser.add_argument("--pressures", dest="pressures", default="",
                        help="Comma-separated subset of pressures (default: all)")
    parser.add_argument("--nside", dest="nside", type=int, default=10,
                        help="Lattice sites per side -> nside^2 lipids per layer [default: 10]")
    parser.add_argument("--zsep", dest="zsep", default="2.0",
                        help="Separation between the two monolayers (nm) [default: 2.0]")
    parser.add_argument("--sbuff", dest="sbuff", default="1.0",
                        help="Solvation buffer passed to 'shape' [default: 1.0]")
    parser.add_argument("--zlayer", dest="zlayer", default="20.0",
                        help="Water slab thickness for namd-solvate (Angstrom) [default: 20.0]")
    parser.add_argument("--saltconc", dest="saltconc", default="0.0",
                        help="Salt concentration in mM/L; 0.0 only neutralises [default: 0.0]")
    parser.add_argument("--cation", dest="cation", default="NA",
                        help="Species of salt cations [default: NA]")
    parser.add_argument("--anion", dest="anion", default="CL",
                        help="Species of salt anions [default: CL]")
    parser.add_argument("--temp", dest="temp", default="300",
                        help="Temperature for the NAMD runs (Kelvin) [default: 300]")
    parser.add_argument("--steps_min", dest="steps_min", default="10000",
                        help="Minimisation steps [default: 10000]")
    parser.add_argument("--steps_equil", dest="steps_equil", default="1000000",
                        help="Equilibration steps [default: 1000000]")
    parser.add_argument("--steps_prod", dest="steps_prod", default="10000000",
                        help="Production steps [default: 10000000]")
    parser.add_argument(
        "--constant_area",
        dest="constant_area",
        choices=("yes", "no"),
        default="yes",
        help="NAMD useConstantArea setting [default: yes]",
    )
    parser.add_argument("--toppar", dest="toppar", default="",
                        help="CHARMM 'toppar' directory to link into each setup "
                             "[default: bench/NAMD/toppar]")
    parser.add_argument("--namd_templates", dest="namd_templates", default="",
                        help="Directory with min/equil/prod_template.conf to link in "
                             "[default: bench/NAMD/inp]")
    parser.add_argument("--force", dest="force", action="store_true",
                        help="Overwrite existing setup directories")

    return parser.parse_args()
# end of parse_args()


@contextmanager
def working_directory(path: Path) -> Iterator[None]:
    """
    Run a block of code with `path` as the current working directory.

    Shapespyer validates input/output directories and derives output file names
    relative to the process' working directory, so the options of a given setup
    are built from inside that setup's own directory.

    Parameters
    ----------
    path : Path
        Directory to switch into for the duration of the block

    Yields
    ------
    None
        Control is handed back to the caller inside `path`
    """
    previous = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(previous)
# end of working_directory()


def dmin_from_apl(apl: float) -> float:
    """
    Convert an area per lipid into the 'shape' lattice spacing.

    Lipids sit on a square grid of spacing dmin (nm) and the XY box is
    (dmin * nside), so each lipid occupies exactly dmin^2. With the APL in A^2
    the spacing in nm is therefore sqrt(APL) / 10.

    Parameters
    ----------
    apl : float
        Target area per lipid (Angstrom^2)

    Returns
    -------
    float
        Lattice spacing in nm, rounded to DMIN_DECIMALS

    Raises
    ------
    ValueError
        If the area per lipid is not positive
    """
    if apl <= 0.0:
        err_msg = f"Area per lipid must be positive, got {apl}"
        raise ValueError(err_msg)

    return round(math.sqrt(apl) / 10.0, DMIN_DECIMALS)
# end of dmin_from_apl()


def apl_from_dmin(dmin: float) -> float:
    """
    Invert `dmin_from_apl` to report the APL that will actually be built.

    Parameters
    ----------
    dmin : float
        Lattice spacing in nm

    Returns
    -------
    float
        Area per lipid in Angstrom^2
    """
    return (dmin * 10.0) ** 2
# end of apl_from_dmin()


def read_recommendations(
    rec_file: Path,
    pressures: list[int],
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """
    Load and validate the APL recommendation artifact.

    Parameters
    ----------
    rec_file : Path
        Path to the recommendations JSON
    pressures : list[int]
        Pressures to keep; an empty list keeps all of them

    Returns
    -------
    tuple[dict[str, Any], list[dict[str, Any]]]
        The full payload and the selected recommendation records

    Raises
    ------
    ValueError
        If the schema version is unknown, or no recommendation is selected
    """
    payload = json.loads(rec_file.read_text(encoding="utf-8"))

    version = payload.get("schema_version")
    if version != SCHEMA_VERSION:
        err_msg = (
            f"Unsupported recommendations schema_version {version} - "
            f"this script understands {SCHEMA_VERSION}"
        )
        raise ValueError(err_msg)

    records = payload.get("recommendations", [])
    if not records:
        err_msg = f"No recommendations found in '{rec_file}'"
        raise ValueError(err_msg)

    if pressures:
        records = [
            record for record in records
            if int(record["pressure_mNm"]) in pressures
        ]
        if not records:
            err_msg = (
                f"None of the requested pressures {pressures} are present "
                f"in '{rec_file}'"
            )
            raise ValueError(err_msg)

    return payload, records
# end of read_recommendations()


def setup_tag(pressure: int, apl: float) -> str:
    """
    Build a filesystem-safe tag identifying one pressure/APL setup.

    Parameters
    ----------
    pressure : int
        Surface pressure in mN/m
    apl : float
        Area per lipid in Angstrom^2

    Returns
    -------
    str
        Tag of the form 'p40_apl48p79'
    """
    return f"p{int(pressure)}_apl{apl:.2f}".replace(".", "p")
# end of setup_tag()


def shape_argv(args: argparse.Namespace, template_name: str, dmin: float) -> list[str]:
    """
    Assemble the 'shape' command line for one monolayer setup.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed command-line arguments
    template_name : str
        Base name of the template file inside the setup's 'inp' directory
    dmin : float
        Lattice spacing in nm

    Returns
    -------
    list[str]
        CLI tokens, starting with the 'shape' program name
    """
    return [
        "shape",
        "--stype=monolayer",
        "--dio=inp,.",
        f"--inp={template_name}",
        "--out=config",
        f"--xout={Path(template_name).suffix}",
        f"--resnames={args.resname}",
        "--molids=1",
        f"--nside={args.nside}",
        f"--dmin={dmin}",
        f"--zsep={args.zsep}",
        f"--sbuff={args.sbuff}",
    ]
# end of shape_argv()


def link_or_copy(source: Path, destination: Path) -> None:
    """
    Make `source` available at `destination`, preferring a symbolic link.

    Setups are meant to be inspected and edited by hand, so auxiliary data
    (force field files, NAMD templates) is linked rather than duplicated. On
    filesystems refusing symbolic links the data is copied instead.

    Parameters
    ----------
    source : Path
        Existing file or directory
    destination : Path
        Path to create
    """
    if destination.is_symlink() or destination.is_file():
        destination.unlink()
    elif destination.is_dir():
        shutil.rmtree(destination)

    try:
        destination.symlink_to(source.resolve())
    except OSError:
        logger.warning(f"Cannot symlink '{source}' - copying instead")
        if source.is_dir():
            shutil.copytree(source, destination)
        else:
            shutil.copy(source, destination)
# end of link_or_copy()


def run_script_lines(
    args: argparse.Namespace,
    record: dict[str, Any],
    dmin: float,
    shape_cmd: str,
    config_base: str,
    config_ext: str,
) -> list[str]:
    """
    Build the lines of the shell script carrying the NAMD preparation chain.

    The chain mirrors the reference workflow in 'bench/NAMD/tests.bsh':
    structure generation, topology, solvation/ionisation, topology of the
    solvated system and finally the NAMD configuration files.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed command-line arguments
    record : dict[str, Any]
        The recommendation this setup was built from
    dmin : float
        Lattice spacing in nm
    shape_cmd : str
        Ready-to-run 'shape' command line
    config_base : str
        Base name (no extension) of the structure 'shape' will produce
    config_ext : str
        Extension of the structure 'shape' will produce

    Returns
    -------
    list[str]
        The script content, one line per element
    """
    structure = config_base + config_ext
    topology = config_base + ".psf"
    solvated = config_base + "_solvated"

    # VL: the auxiliary data is linked by the script rather than at generation time,
    # so that a setup can be re-pointed at a different CHARMM distribution without
    # being regenerated:  TOPPAR=/path/to/toppar ./run_setup.sh
    # Anything already linked in by --toppar / --namd_templates is left alone.
    toppar_src = args.toppar or "${SHAPESPYER_ROOT:-${REPO_ROOT:-bench/NAMD}}/toppar"
    templates_src = (
        args.namd_templates or "${SHAPESPYER_ROOT:-${REPO_ROOT:-bench/NAMD}}/inp"
    )

    header = [
        "#!/bin/bash",
        "",
        f"# Shapespyer/NAMD setup for pi = {record['pressure_mNm']} mN/m",
        (
            f"# Requested APL = {record['target_apl_A2']} A^2 "
            f"(strategy: {record['strategy']})"
        ),
        f"# Lattice spacing dmin = {dmin} nm -> APL = {apl_from_dmin(dmin):.4f} A^2",
        f"# Lipids per monolayer = {args.nside ** 2} ({args.nside} x {args.nside})",
        "#",
        "# Generated by namd-setup-from-apl - edit freely before running.",
    ]

    body = [
        "",
        "set -e",
        'cd "$(dirname "$0")"',
        "",
        "# 0. force field and NAMD configuration templates",
        f'TOPPAR="${{TOPPAR:-{toppar_src}}}"',
        f'NAMD_TEMPLATE_DIR="${{NAMD_TEMPLATE_DIR:-{templates_src}}}"',
        "",
        'if [ ! -d "$TOPPAR" ]; then',
        (
            '    echo "ERROR: toppar directory \'$TOPPAR\' not found -"'
            ' "set TOPPAR=<dir> or regenerate with --toppar" >&2'
        ),
        "    exit 1",
        "fi",
        '[ -e toppar ] || ln -s "$TOPPAR" toppar',
        "",
        f'for conf in {" ".join(NAMD_TEMPLATES)}; do',
        '    if [ ! -e "$conf" ]; then',
        '        if [ -f "$NAMD_TEMPLATE_DIR/$conf" ]; then',
        '            ln -s "$NAMD_TEMPLATE_DIR/$conf" "$conf"',
        "        else",
        (
            '            echo "WARNING: NAMD template \'$conf\' not found in'
            ' \'$NAMD_TEMPLATE_DIR\'" >&2'
        ),
        "        fi",
        "    fi",
        "done",
        "",
        "# 1. build the paired monolayers at the requested area per lipid",
        shape_cmd,
        "",
        "# 2. topology of the dry system",
        f"namd-setup-psf --inp {structure} --out {topology}",
        "",
        "# 3. add water and ions",
        f"namd-solvate --inp {structure},{topology} \\",
        "    --layer_type monolayer \\",
        f"    --out {solvated}{config_ext} \\",
        f"    --zlayer {args.zlayer} \\",
        f"    --cation {args.cation} --anion {args.anion} \\",
        f"    --saltconc {args.saltconc}",
        "",
        "# 4. topology of the solvated/ionised system",
        f"namd-setup-psf --inp {solvated}{config_ext} --out {solvated}.psf",
        "",
        "# 5. NAMD configuration files: minimisation, equilibration, production",
        f"namd-setup-equil --struct {solvated} \\",
        f"    --temp {args.temp} \\",
        f"    --steps_min {args.steps_min} \\",
        f"    --steps_equil {args.steps_equil} \\",
        f"    --steps_prod {args.steps_prod} \\",
        f"    --constant_area {args.constant_area} \\",
        f"    --out_min {solvated}_min.conf \\",
        f"    --out_equil {solvated}_equil.conf \\",
        f"    --out_prod {solvated}_prod.conf",
        "",
    ]

    return header + body
# end of run_script_lines()


def write_executable(script_file: Path, lines: list[str]) -> None:
    """
    Write a shell script and make it executable.

    Parameters
    ----------
    script_file : Path
        Path of the script to write
    lines : list[str]
        The script content, one line per element
    """
    with script_file.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(lines))
    script_file.chmod(0o755)
# end of write_executable()


def build_setup(
    args: argparse.Namespace,
    record: dict[str, Any],
    root_dir: Path,
    template_file: Path,
) -> dict[str, Any]:
    """
    Create one setup directory for a single pressure/APL recommendation.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed command-line arguments
    record : dict[str, Any]
        One entry of the 'recommendations' list
    root_dir : Path
        Root directory holding all setups
    template_file : Path
        Path of the single-molecule template file

    Returns
    -------
    dict[str, Any]
        Description of the setup, for the summary manifest

    Raises
    ------
    FileExistsError
        If the setup directory exists and `--force` was not given
    """
    pressure = int(record["pressure_mNm"])
    requested_apl = float(record["target_apl_A2"])
    dmin = dmin_from_apl(requested_apl)

    tag = setup_tag(pressure, requested_apl)
    setup_dir = root_dir / tag

    if setup_dir.is_dir():
        if not args.force:
            err_msg = (
                f"Setup directory '{setup_dir}' already exists - "
                "use --force to overwrite"
            )
            raise FileExistsError(err_msg)
        shutil.rmtree(setup_dir)

    inp_dir = setup_dir / "inp"
    inp_dir.mkdir(parents=True)

    template_name = template_file.name
    shutil.copy(template_file, inp_dir / template_name)

    if args.toppar:
        link_or_copy(Path(args.toppar), setup_dir / "toppar")

    if args.namd_templates:
        for template in NAMD_TEMPLATES:
            source = Path(args.namd_templates) / template
            if source.is_file():
                link_or_copy(source, setup_dir / template)
            else:
                logger.warning(f"NAMD template '{source}' not found - skipped")

    argv = shape_argv(args, template_name, dmin)

    # VL: options are validated, and the output name derived, from inside the
    # setup directory so that the dumped YAML stays relocatable
    with working_directory(setup_dir):
        options = InputParser().parseCLI(argv)
        config_file = Path(WriterHandler(options).dfout).name
        config_base = Path(config_file).stem
        config_ext = Path(config_file).suffix

        OptionsSerDes.dump_validated_yaml(options, f"{config_base}.inp.yaml")

        write_executable(
            Path("run_setup.sh"),
            run_script_lines(
                args, record, dmin, " ".join(argv), config_base, config_ext
            ),
        )

    actual_apl = apl_from_dmin(dmin)
    logger.info(
        f"Setup '{tag}': dmin = {dmin} nm, APL = {actual_apl:.4f} A^2, "
        f"structure = {config_file}"
    )

    return {
        "tag": tag,
        "directory": tag,
        "pressure_mNm": pressure,
        "requested_apl_A2": requested_apl,
        "actual_apl_A2": actual_apl,
        "dmin_nm": dmin,
        "nside": args.nside,
        "lipids_per_monolayer": args.nside ** 2,
        "strategy": record.get("strategy"),
        "constant_area": args.constant_area,
        "bracket_low_A2": record.get("bracket_low_A2"),
        "bracket_high_A2": record.get("bracket_high_A2"),
        "shape_command": " ".join(argv),
        "shape_yaml": f"{config_base}.inp.yaml",
        "structure_file": config_file,
        "run_script": "run_setup.sh",
    }
# end of build_setup()


def write_run_all(root_dir: Path, setups: list[dict[str, Any]]) -> Path:
    """
    Write a driver script running every generated setup in turn.

    Parameters
    ----------
    root_dir : Path
        Root directory holding all setups
    setups : list[dict[str, Any]]
        Setup descriptions returned by `build_setup`

    Returns
    -------
    Path
        Path of the driver script
    """
    lines = [
        "#!/bin/bash",
        "",
        "# Run every setup generated by namd-setup-from-apl, by ascending pressure.",
        "",
        "set -e",
        'cd "$(dirname "$0")"',
        "",
    ]
    for setup in setups:
        lines.extend([
            (
                f"echo '=== {setup['tag']} (pi = {setup['pressure_mNm']} mN/m, "
                f"APL = {setup['actual_apl_A2']:.2f} A^2) ==='"
            ),
            f"./{setup['directory']}/{setup['run_script']}",
            "",
        ])

    script_file = root_dir / "run_all.sh"
    write_executable(script_file, lines)

    return script_file
# end of write_run_all()


def main() -> None:
    """
    Generate one Shapespyer/NAMD setup per recommended area per lipid.

    Raises
    ------
    FileNotFoundError
        If the single-molecule template file does not exist
    """
    LogConfiguration()

    args = parse_args()

    pressures = [
        int(value) for value in args.pressures.split(",") if value.strip()
    ]

    template_file = Path(args.template)
    if not template_file.is_file():
        err_msg = f"Template file not found: '{template_file}'"
        raise FileNotFoundError(err_msg)

    rec_file = Path(args.rec)
    payload, records = read_recommendations(rec_file, pressures)

    root_dir = Path(args.outdir).resolve()
    root_dir.mkdir(parents=True, exist_ok=True)

    setups = [
        build_setup(args, record, root_dir, template_file)
        for record in sorted(records, key=lambda rec: int(rec["pressure_mNm"]))
    ]

    driver = write_run_all(root_dir, setups)

    manifest = {
        "schema_version": SCHEMA_VERSION,
        "source_recommendations": _portable_path(rec_file, root_dir),
        "source_summary": payload.get("source_summary"),
        "template": _portable_path(template_file, root_dir),
        "resname": args.resname,
        "setups": setups,
    }

    manifest_file = root_dir / "setup_manifest.json"
    manifest_file.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    print(f"Wrote {len(setups)} setup(s) under '{root_dir}'")  # noqa: T201
    print(f"Summary: {manifest_file}")  # noqa: T201
    print(f"Driver:  {driver}")  # noqa: T201
# end of main()


if __name__ == "__main__":
    main()
