
from pathlib import Path
import nbformat as nbf

# The workshop notebook and its input files live together.
workshop_dir = Path(__file__).resolve().parent
notebook_path = workshop_dir / "02_Preparing_and_Simulating_a_POPC_Bilayer.ipynb"

nb = nbf.v4.new_notebook()
cells = []

def markdown(text):
    cells.append(nbf.v4.new_markdown_cell(text.strip()))

def code(text):
    cells.append(nbf.v4.new_code_cell(text.strip()))


markdown("""
# Tutorial 2 — Preparing and Simulating a POPC Bilayer with NAMD

## Learning objectives

By the end of this tutorial, you will be able to:

1. Generate a NAMD-compatible PSF topology for a POPC bilayer.
2. Solvate the membrane and add ions at a specified salt concentration.
3. Prepare and run minimisation, equilibration and production simulations with NAMD.
4. Analyse the resulting trajectory using `ana trajectory`, including number-density and scattering-length-density profiles.

**Requirements:** Shapespyer, Jupyter, NumPy, nglview and ipywidgets.

**Working directory:** Run this notebook from `examples/workshops/`.
""")

markdown("""
## 1. Introduction

In Tutorial 1, we constructed a POPC lipid bilayer containing 200 lipids
using Shapespyer. We will now prepare that structure for molecular
dynamics simulations with NAMD.

The structure generated in Tutorial 1 contains the atomic coordinates
of the membrane, but further preparation is required before simulation.

We will:

1. Generate a PSF (Protein Structure File) containing the molecular
   topology, including atoms, bonds, angles and dihedrals.
2. Add water molecules around the membrane and introduce NaCl ions.
3. Generate the topology of the complete solvated system.
4. Prepare NAMD configuration files for energy minimisation,
   equilibration and production.
5. Run a short demonstration simulation and examine its trajectory.

The PDB file describes the atomic coordinates, while the PSF provides
the molecular connectivity and topology required by NAMD. Force-field
parameter files supply the interaction parameters.

**Prerequisite:** Complete Tutorial 1 first. This notebook expects
`outputs/tutorial_01/config_POPC_bilayer_ns10_zs0A.pdb`.

**Important:** The short simulations used in this workshop are for
demonstration only and are not sufficient for production-quality
molecular dynamics.
""")

markdown("""
## 2. Generate the initial PSF topology

We will use the POPC bilayer generated in Tutorial 1.

The first step is to create a NAMD-compatible PSF file containing
the molecular topology of the membrane.
""")



code("""
from pathlib import Path
import shutil
import nglview as nv
import numpy as np
import matplotlib.pyplot as plt

# Reuse the POPC bilayer generated in Tutorial 01.
input_pdb = Path("outputs/tutorial_01/config_POPC_bilayer_ns10_zs0A.pdb")

assert input_pdb.is_file(), (
    "The POPC bilayer from Tutorial 01 was not found. "
    "Please complete Tutorial 01 in the same Colab runtime "
    "before starting Tutorial 02."
)

output_dir = Path("outputs/tutorial_02")
output_dir.mkdir(parents=True, exist_ok=True)

bilayer_pdb = output_dir / input_pdb.name
shutil.copy2(input_pdb, bilayer_pdb)

print("Using the bilayer generated in Tutorial 01:")
print(bilayer_pdb)
""")


markdown("""
### Generate the PSF

The `namd-setup-psf` command creates a topology file from the
bilayer coordinates.

Both the PDB and PSF files will be used during subsequent
solvation and simulation steps.
""")

code("""
!namd-setup-psf --inp outputs/tutorial_02/config_POPC_bilayer_ns10_zs0A.pdb --out outputs/tutorial_02/config_POPC_bilayer_ns10_zs0A.psf
""")



markdown("""
## 3. Solvate and ionise the POPC bilayer

A lipid membrane must be surrounded by water before performing
molecular dynamics simulations.

We use `namd-solvate` to:

- Add water layers extending 20 Å along the membrane normal.
- Introduce NaCl at a nominal concentration of 0.15 M (150 mM).
- Produce a PDB containing the membrane, water and ions.

**Note:** The `--saltconc` option expects mol/L in the current
implementation, despite the incorrect units shown in its help text.
""")

code("""
!namd-solvate --inp outputs/tutorial_02/config_POPC_bilayer_ns10_zs0A.pdb,outputs/tutorial_02/config_POPC_bilayer_ns10_zs0A.psf --out outputs/tutorial_02/POPC-TIP3P-NA-CL_bilayer.pdb --zlayer 20 --saltconc 0.15 --layer_type bilayer
""")

markdown("""
### Visualise the solvated membrane

Inspect the resulting structure. Notice how the water molecules
surround both sides of the POPC bilayer.
""")

code("""
solvated_pdb = output_dir / "POPC-TIP3P-NA-CL_bilayer.pdb"

assert solvated_pdb.is_file(), "Solvated PDB not found."

view = nv.show_structure_file(str(solvated_pdb))
view.clear_representations()

# POPC bilayer
view.add_licorice(
    selection="POPC",
    color="element",
    radius_scale=0.6
)

# TIP3 water oxygen atoms
view.add_spacefill(
    selection="TIP3 and _O",
    color="dodgerblue",
    radius_scale=0.3,
    opacity=0.7
)

# Sodium and chloride ions
view.add_spacefill(
    selection="SOD or CLA",
    color="element",
    radius_scale=0.8
)

view.center()
view
""")



markdown("""
## 4. Generate the topology of the solvated system

After adding water and ions, the original PSF is no longer sufficient:
it describes only the POPC bilayer.

We must generate a new PSF containing all atoms in the complete
system, including the membrane, water molecules and ions.

The resulting PDB and PSF files will be used to prepare the NAMD
simulation.
""")

code("""
!namd-setup-psf --inp outputs/tutorial_02/POPC-TIP3P-NA-CL_bilayer.pdb --out outputs/tutorial_02/POPC-TIP3P-NA-CL_bilayer.psf
""")

markdown("""
### Verify the generated topology

Check that both the PDB and PSF files exist before proceeding.
""")

code("""
final_pdb = output_dir / "POPC-TIP3P-NA-CL_bilayer.pdb"
final_psf = output_dir / "POPC-TIP3P-NA-CL_bilayer.psf"

assert final_pdb.is_file(), "Final PDB file not found."
assert final_psf.is_file(), "Final PSF file not found."

print(f"PDB: {final_pdb}")
print(f"PSF: {final_psf}")
print("The solvated system is ready for NAMD configuration.")
""")



markdown("""
## 5. Prepare the NAMD simulation

Shapespyer can generate the configuration files required for three
successive simulation stages:

1. **Energy minimisation** — relaxes the initial structure.
2. **Equilibration** — allows the solvated membrane to adjust.
3. **Production** — generates the trajectory used for analysis.

We will prepare short example configurations to demonstrate the workflow.

**NAMD is not required for this workshop.** We will use precomputed
simulation results in the following sections.
""")

code("""
from pathlib import Path
from urllib.request import urlretrieve

# Download the CHARMM parameter files required by NAMD.
toppar_dir = Path("toppar")
toppar_dir.mkdir(exist_ok=True)

parameter_base_url = (
    "https://gitlab.com/simnavi/shapespyer/-/raw/"
    "workshop-tutorials/examples/workshops/toppar/"
)

parameter_files = (
    "par_all36_lipid.prm",
    "par_all36_prot.prm",
    "par_all27_prot_na.prm",
)

for filename in parameter_files:
    destination = toppar_dir / filename

    if not destination.is_file():
        urlretrieve(parameter_base_url + filename, destination)

    assert destination.is_file() and destination.stat().st_size > 0, (
        f"Missing or empty CHARMM parameter file: {destination}"
    )
    print(f"Ready: {destination}")

# Download NAMD configuration templates for Colab.
template_base_url = (
    "https://gitlab.com/simnavi/shapespyer/-/raw/"
    "workshop-tutorials/examples/NAMD_POPC_Bilayer/inp/"
)

template_files = (
    "min_template.conf",
    "equil_template.conf",
    "prod_template.conf",
)

for filename in template_files:
    destination = Path(filename)

    if not destination.is_file():
        urlretrieve(template_base_url + filename, destination)

    assert destination.is_file() and destination.stat().st_size > 0, (
        f"Missing or empty NAMD template: {destination}"
    )
    print(f"Ready: {destination}")
""")

markdown("""
### Generate minimisation, equilibration and production configurations

For this demonstration, we request 100 minimisation steps and
1,000 steps for each MD stage. These short runs are intended only
to test the workflow, not to produce scientifically equilibrated results.
""")

code("""
!namd-setup-equil --struct outputs/tutorial_02/POPC-TIP3P-NA-CL_bilayer --out_min outputs/tutorial_02/POPC_min.conf --out_equil outputs/tutorial_02/POPC_equil.conf --out_prod outputs/tutorial_02/POPC_prod.conf --temp 300 --steps_min 100 --steps_equil 1000 --steps_prod 1000
""")

code("""
for filename in ("POPC_min.conf", "POPC_equil.conf", "POPC_prod.conf"):
    config = output_dir / filename
    assert config.is_file(), f"Missing configuration: {config}"
    print(f"Generated: {config}")
""")

markdown("""
### Prepare the short demonstration minimisation

We will run **100 minimisation steps** to demonstrate how NAMD works.

This is not sufficient to relax the membrane fully. Longer minimisation,
equilibration and production results will be provided separately.

We use a different output prefix (`POPC_demo_min`) so the demonstration
cannot overwrite the reference simulation results.
""")

code("""
from pathlib import Path

original_config = output_dir / "POPC_min.conf"
demo_config = output_dir / "POPC_demo_min.conf"

content = original_config.read_text()

# NAMD needs paths that resolve correctly in the Colab environment.
content = content.replace(
    "outputs/tutorial_02/",
    str(output_dir.resolve()) + "/"
)
content = content.replace(
    "toppar/",
    str(Path("toppar").resolve()) + "/"
)

# Give the demonstration its own output files.
lines = content.splitlines()
lines = [
    f"outputName {output_dir.resolve() / 'POPC_demo_min'}"
    if line.lstrip().startswith("outputName")
    else line
    for line in lines
]

demo_config.write_text("\\n".join(lines) + "\\n")

print(f"Demonstration configuration: {demo_config}")
print(f"Output prefix: {output_dir.resolve() / 'POPC_demo_min'}")
""")

markdown("""
## 6. Optional: Run a short NAMD energy minimisation

This optional exercise demonstrates 100 steps of energy minimisation
using NAMD 3.

**The default workshop does not require NAMD.** You can run all cells
and continue to Sections 7 and 8 using the precomputed trajectory.

100 minimisation steps are for demonstration only and are not
sufficient for production-quality molecular dynamics.

### Download and install your own NAMD copy

To run the optional minimisation in Google Colab:

1. Visit the [official NAMD website](https://www.ks.uiuc.edu/Research/namd/).
2. Register and follow the official download instructions.
3. Download **NAMD 3.0.2, Linux x86-64 multicore**.
4. Save `NAMD_3.0.2_Linux-x86_64-multicore.tar.gz`
   on your computer.
5. In Colab, open the **Files** panel on the left.
6. Right-click the `/content` folder and select **Upload**.
7. Upload the downloaded `.tar.gz` archive.
8. Change `RUN_NAMD = False` to `RUN_NAMD = True` below.
9. Run the installation cell and then the minimisation cell.

The installation cell extracts the archive into `/content`
and locates the `namd3` executable automatically.

For simulations on your own computer, obtain the appropriate
NAMD distribution for your operating system and architecture.

NAMD is distributed separately from Shapespyer.
""")

code("""
from pathlib import Path
import tarfile

# Enable only if you have downloaded and uploaded NAMD.
RUN_NAMD = False

namd_exe = None

if RUN_NAMD:
    archive = Path(
        "/content/NAMD_3.0.2_Linux-x86_64-multicore.tar.gz"
    )
    namd_exe = Path(
        "/content/NAMD_3.0.2_Linux-x86_64-multicore/namd3"
    )

    if not namd_exe.is_file():
        assert archive.is_file(), (
            f"Missing NAMD archive: {archive}. "
            "Download it from the official website and "
            "upload it to /content."
        )

        print("Extracting NAMD...")
        with tarfile.open(archive, "r:gz") as tar:
            tar.extractall(path="/content", filter="data")

    assert namd_exe.is_file(), (
        f"NAMD executable not found: {namd_exe}"
    )
    print(f"NAMD executable: {namd_exe}")
else:
    print("Optional NAMD installation skipped.")
    print("You can continue directly to Section 7.")
""")

markdown("""
### Optional: Run the 100-step minimisation

If `RUN_NAMD = True`, the following cell runs the demonstration
using `POPC_demo_min.conf`, prepared in Section 5.

The simulation takes approximately two minutes on a typical
Colab CPU runtime, although execution time may vary.

Its output prefix is `POPC_demo_min`, so it will not overwrite
the precomputed reference simulation.

If `RUN_NAMD = False`, the cell skips the simulation automatically.
""")

code("""
import subprocess

if RUN_NAMD:
    assert namd_exe is not None and namd_exe.is_file(), (
        "NAMD is not installed. Run the preceding installation cell."
    )

    config = output_dir / "POPC_demo_min.conf"
    log_file = output_dir / "POPC_demo_min.log"

    with log_file.open("w") as log:
        result = subprocess.run(
            [str(namd_exe), "+p2", str(config)],
            stdout=log,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=600,
        )

    print("NAMD return code:", result.returncode)
    print("\\nLast 20 lines of the log:")
    print("\\n".join(
        log_file.read_text(errors="replace").splitlines()[-20:]
    ))

    assert result.returncode == 0, (
        f"NAMD minimisation failed. Inspect {log_file}"
    )
else:
    print("NAMD minimisation skipped (optional exercise).")
    print("Continue to Section 7 for trajectory analysis.")
""")

markdown("""
### What did we obtain?

NAMD writes several files containing the minimised coordinates,
velocities and simulation-cell information.

These files can be used to restart a simulation, but the structure
is **not yet sufficiently minimised for production dynamics**.

In a complete simulation workflow, we would continue with longer
minimisation, equilibration and production runs.

For the remainder of this workshop, we will use a precomputed
POPC trajectory so that everyone can explore trajectory analysis
without waiting for a full molecular dynamics simulation.
""")

markdown("""
## 7. Visualise a precomputed POPC trajectory

Running a molecular dynamics simulation can take considerable time.
To make this workshop accessible without NAMD, we will use a
precomputed POPC simulation included in the Shapespyer examples.

The reference dataset contains:

- A PDB structure describing the simulated system.
- A PSF topology containing the molecular connectivity.
- A production DCD trajectory containing 100 saved frames.

**Note:** This reference simulation is separate from the system
generated earlier in this tutorial. We therefore use its own matching
structure and trajectory files.

### Load the reference trajectory

We use MDTraj to read the trajectory and NGLView to visualise it.
""")

code("""
from pathlib import Path
from urllib.request import urlretrieve

reference_dir = Path("outputs/tutorial_02/reference")
reference_dir.mkdir(parents=True, exist_ok=True)

reference_base_url = (
    "https://gitlab.com/simnavi/shapespyer/-/raw/"
    "workshop-tutorials/examples/workshops/reference/"
)

for filename in (
    "POPC_reference.pdb",
    "POPC_reference.psf",
    "POPC_reference_prod.dcd",
):
    destination = reference_dir / filename

    if not destination.is_file():
        print(f"Downloading {filename}...")
        urlretrieve(reference_base_url + filename, destination)

    assert destination.is_file() and destination.stat().st_size > 0, (
        f"Missing or empty reference file: {destination}"
    )

    print(f"Ready: {destination}")
""")

code("""
import mdtraj as md

reference_pdb = reference_dir / "POPC_reference.pdb"
reference_psf = reference_dir / "POPC_reference.psf"
reference_dcd = reference_dir / "POPC_reference_prod.dcd"

for path in (reference_pdb, reference_psf, reference_dcd):
    assert path.is_file(), f"Missing reference file: {path}"

trajectory = md.load(str(reference_dcd), top=str(reference_pdb))

print(f"Atoms: {trajectory.n_atoms}")
print(f"Residues: {trajectory.n_residues}")
print(f"Frames: {trajectory.n_frames}")
""")


markdown("""
### Explore membrane dynamics

The interactive viewer below displays the POPC bilayer from the
production trajectory.

Use the playback controls to move between saved frames.
You can rotate and zoom the structure using your mouse.

For clarity, water molecules and ions are hidden in this initial view.
""")

code("""
# Select POPC atoms using MDTraj
import ipywidgets as widgets
from IPython.display import display

lipid_atoms = trajectory.topology.select("resname POPC")
lipid_trajectory = trajectory.atom_slice(lipid_atoms)

print(f"Selected {lipid_trajectory.n_atoms} atoms from 200 POPC molecules.")

# Display only the lipid bilayer
trajectory_view = nv.show_mdtraj(lipid_trajectory)
trajectory_view.clear_representations()
trajectory_view.add_ball_and_stick()
trajectory_view.center()

# Custom trajectory slider for reliable playback in Google Colab
frame_slider = widgets.IntSlider(
    value=0,
    min=0,
    max=lipid_trajectory.n_frames - 1,
    step=1,
    description="Frame:",
    continuous_update=True
)

def update_frame(change):
    if change["name"] == "value":
        trajectory_view.frame = change["new"]

frame_slider.observe(update_frame, names="value")

display(trajectory_view)
display(frame_slider)
""")

markdown("""
### Things to observe

As you play the trajectory, consider:

- Do the POPC molecules remain organised into two leaflets?
- How do the lipid tails fluctuate over time?
- Does the membrane remain approximately planar?
- Why is it important to equilibrate a membrane before analysing
  its structural properties?

The next section will introduce quantitative trajectory analysis
using Shapespyer's `ana trajectory` functionality.
""")



markdown("""
## 8. Density Profiles: Connecting Molecular Dynamics to Neutron Reflectometry

A molecular dynamics trajectory provides atomic coordinates at successive
simulation times. We can use these coordinates to calculate how the
different components of the membrane are distributed along the membrane
normal (the z-axis).

In this section, we will use Shapespyer's `ana-trajectory` command to
calculate:

- **Number density (ND):** the number of atoms or molecular groups per unit volume.
- **Neutron scattering-length density (SLD):** the coherent neutron
  scattering length per unit volume.

We will examine the distributions of lipid atoms, water and the total
neutron SLD profile.

For this workshop, we use a compact reference trajectory containing 20 frames sampled from a longer production simulation. We analyse all 20 frames to demonstrate the calculation of density profiles. These results are illustrative and should not be interpreted as statistically converged.
""")
code("""
from pathlib import Path

analysis_dir = Path("outputs/tutorial_02")
analysis_dir.mkdir(parents=True, exist_ok=True)

# Use the precomputed reference trajectory downloaded in Section 7.
reference_pdb = reference_dir / "POPC_reference.pdb"
reference_dcd = reference_dir / "POPC_reference_prod.dcd"

assert reference_pdb.is_file(), f"Missing reference PDB: {reference_pdb}"
assert reference_dcd.is_file(), f"Missing reference DCD: {reference_dcd}"

!ana-trajectory \\
    --inp {reference_dcd} \\
    --ref {reference_pdb} \\
    --rnames POPC \\
    --wname TIP3 \\
    --dtypes nden,nsld \\
    --zbin 0.1 \\
    --freq 1

print("Density analysis completed.")
""")



markdown("""
### Understanding the output files

Shapespyer saves the calculated profiles as two-column `.dat` files:
the z-position (nm) and the corresponding density value.

For example, `POPC_reference_prod_znden_ATOM_P_POPC_avr.dat`
contains the average number-density profile of phosphorus atoms in POPC.

The filenames distinguish the density type (`znden`, `znsld` or `zmden`),
the representation (`ATOM` or `UAGR`), the chemical component and,
where applicable, the residue (`POPC` or `TIP3`).

The neutron SLD is expressed in units of 10⁻⁶ Å⁻².
""")



markdown("""
### Plotting the density profiles

We will first examine the distributions of phosphorus, carbon and water
oxygen atoms across the bilayer. These profiles help us identify the
lipid headgroup regions, hydrocarbon interior and surrounding water.

Next, we will plot the total neutron SLD calculated from the atomic
and united-atom representations.
""")

code("""
import numpy as np
import matplotlib.pyplot as plt

profile_dir = Path("outputs/tutorial_02/reference")
prefix = "POPC_reference_prod"

def load_profile(suffix):
    filename = profile_dir / f"{prefix}_{suffix}_avr.dat"
    return np.loadtxt(filename, unpack=True)

fig, ax = plt.subplots(figsize=(9, 5))

for suffix, label in [
    ("znden_ATOM_P_POPC", "POPC phosphorus"),
    ("znden_ATOM_C_POPC", "POPC carbon"),
    ("znden_ATOM_O_TIP3", "Water oxygen"),
]:
    z, density = load_profile(suffix)
    ax.plot(z, density, label=label)

ax.set_xlabel("Position along membrane normal, z (nm)")
ax.set_ylabel("Number density (atoms/nm³)")
ax.set_title("Atomic number-density profiles across the POPC bilayer")
ax.legend()
ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()
""")

code("""
fig, ax = plt.subplots(figsize=(9, 5))

for suffix, label in [
    ("znsld_ATOMS", "Atomic representation"),
    ("znsld_UAGRS", "United-atom representation"),
]:
    z, sld = load_profile(suffix)
    ax.plot(z, sld, label=label)

ax.axhline(0, color="gray", linewidth=0.8)
ax.set_xlabel("Position along membrane normal, z (nm)")
ax.set_ylabel("Neutron SLD (10⁻⁶ Å⁻²)")
ax.set_title("Neutron scattering-length density of the POPC bilayer")
ax.legend()
ax.grid(alpha=0.3)
plt.tight_layout()
plt.show()
""")

markdown("""
### Interpreting the results

Consider the following questions:

1. Why does phosphorus have two peaks on opposite sides of the bilayer?
2. Where is the carbon density highest, and what does this tell us
   about the lipid tails?
3. How does the water distribution change towards the bilayer centre?
4. Why can the neutron SLD be negative in hydrogen-rich regions?
5. How closely do the atomic and united-atom SLD profiles agree?

**Note:** These profiles use a small subset of the reference trajectory
for demonstration. More frames are needed for statistically reliable
density profiles.
""")


nb.cells = cells
nb.metadata = {
    "kernelspec": {
        "display_name": "Python 3",
        "language": "python",
        "name": "python3",
    },
    "language_info": {"name": "python"},
}

nbf.write(nb, notebook_path)
print(f"Created {notebook_path}")
