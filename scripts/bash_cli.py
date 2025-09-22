"""This Module holds entry points for Shapespyer bash scripts.
"""
import os
import subprocess
import sys
import logging

from shapes.basics.utils import configure_logging


def call_script(script_name: str, *args):
    logger = configure_logging(logging.DEBUG)

    if sys.platform.startswith("win"):
        logger.error("The script is not available on Windows")
        return
    
    scripts_dir = os.path.dirname(os.path.realpath(__file__))
    sys.argv[0] = os.path.join(scripts_dir, script_name)

    all_args = sys.argv.copy()
    if len(all_args) > 1 and "jupyter/runtime/kernel" in all_args[1]:
        all_args.pop(1)
    all_args.extend(args)

    log = subprocess.run(all_args, capture_output=True, text=True)
    logger.debug(log.stdout)

def gmx_add_ions_solv(*args):
    call_script("gmx-add-ions-solv.bsh", *args)

def gmx_ana_clusters_for():
    call_script("gmx-ana-clusters-for.bsh")

def gmx_ana_clusters_prl():
    call_script("gmx-ana-clusters-prl.bsh")

def gmx_ana_clusters():
    call_script("gmx-ana-clusters.bsh")

def gmx_ana_gyration_dirs():
    call_script("gmx-ana-gyration-dirs.bsh")

def gmx_ana_gyration_pieces():
    call_script("gmx-ana-gyration-pieces.bsh")

def gmx_ana_gyration():
    call_script("gmx-ana-gyration.bsh")

def gmx_ana_maxclust_for():
    call_script("gmx-ana-maxclust-for.bsh")

def gmx_ana_solvation():
    call_script("gmx-ana-solvation.bsh")

def gmx_center_cluster():
    call_script("gmx-center-cluster.bsh")

def gmx_equilibrate():
    call_script("gmx-equilibrate.bsh")

def gmx_posres_gro():
    call_script("gmx-posres-gro.bsh")

def gmx_run_for():
    call_script("gmx-run-for.bsh")

def gmx_setup_equil():
    call_script("gmx-setup-equil.bsh")

def gmx_setup_multi():
    call_script("gmx-setup-multi.bsh")
