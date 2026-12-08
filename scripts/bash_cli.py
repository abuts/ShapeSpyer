"""This Module holds entry points for Shapespyer bash scripts.
"""
import os
from subprocess import PIPE, Popen, STDOUT
import sys
from pathlib import Path

from shapes.basics.utils import LogConfiguration


def call_script(script_name: str, *args, cwd: str | Path | None = None) -> int | None:
    """Invoke a bundled bash helper script without mutating ``sys.argv``."""
    logger = LogConfiguration().logger

    if sys.platform.startswith("win"):
        logger.error("The script is not available on Windows")
        return None

    forwarded_args = list(sys.argv[1:])
    if forwarded_args and "jupyter/runtime/kernel" in forwarded_args[0]:
        forwarded_args.pop(0)
    forwarded_args.extend(str(a) for a in args)

    script_path = str(Path(__file__).resolve().parent / script_name)
    cmd = ["bash", script_path, *forwarded_args]
    script_with_args = " ".join([script_name, *forwarded_args])

    logger.debug(f"Starting script {cmd}")

    with Popen(cmd, stdout=PIPE, stderr=STDOUT, text=True, cwd=cwd) as process:
        stdout = process.stdout
        if stdout is not None:
            for line in stdout:
                logger.info(line.rstrip())

        # AB: when used in Jupiter-notebooks this log-message spits the full pwd which
        # (1) may differ from the target `shapespyer/examples/<UseCase>` 
        # (2) should not be seen in public repository!
        logger.debug(f"Command '{script_with_args}' terminated with code {process.returncode}")
        return process.returncode
        

def gmx_add_ions_solv(*args):
    call_script("gmx-add-ions-solv.bsh", *args)

def gmx_ana_clusters_for(*args):
    call_script("gmx-ana-clusters-for.bsh", *args)

def gmx_ana_clusters_prl(*args):
    call_script("gmx-ana-clusters-prl.bsh", *args)

def gmx_ana_clusters(*args):
    call_script("gmx-ana-clusters.bsh", *args)

def gmx_ana_gyration_dirs(*args):
    call_script("gmx-ana-gyration-dirs.bsh", *args)

def gmx_ana_gyration_pieces(*args):
    call_script("gmx-ana-gyration-pieces.bsh", *args)

def gmx_ana_gyration(*args):
    call_script("gmx-ana-gyration.bsh", *args)

def gmx_ana_maxclust_for(*args):
    call_script("gmx-ana-maxclust-for.bsh", *args)

def gmx_ana_solvation(*args):
    call_script("gmx-ana-solvation.bsh", *args)

def gmx_center_cluster(*args):
    call_script("gmx-center-cluster.bsh", *args)

def gmx_equilibrate(*args):
    call_script("gmx-equilibrate.bsh", *args)

def gmx_posres_gro(*args):
    call_script("gmx-posres-gro.bsh", *args)

def gmx_run_for(*args):
    call_script("gmx-run-for.bsh", *args)

def gmx_setup_equil(*args):
    call_script("gmx-setup-equil.bsh", *args)

def gmx_setup_multi(*args):
    call_script("gmx-setup-multi.bsh", *args)
