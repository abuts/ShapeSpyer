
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

input_pdb = Path("outputs/tutorial_01/config_POPC_bilayer_ns10_zs0A.pdb")
output_dir = Path("outputs/tutorial_02")
output_dir.mkdir(parents=True, exist_ok=True)

# Reuse the CHARMM topology and parameter files from the existing example.
toppar_source = Path("../NAMD_POPC_Bilayer/toppar").resolve()
toppar_link = Path("toppar")

assert toppar_source.is_dir(), "CHARMM topology directory not found."

if not toppar_link.exists() and not toppar_link.is_symlink():
    toppar_link.symlink_to(toppar_source, target_is_directory=True)

assert toppar_link.is_dir(), "The toppar directory is unavailable."

assert input_pdb.is_file(), (
    "Tutorial 1 bilayer not found. Please complete Tutorial 1 first."
)

bilayer_pdb = output_dir / input_pdb.name
shutil.copy2(input_pdb, bilayer_pdb)

print(f"Input structure: {bilayer_pdb}")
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
from shutil import copy2

# The configuration generator searches for templates in the working directory.
template_dir = Path("../NAMD_POPC_Bilayer/inp")

for filename in (
    "min_template.conf",
    "equil_template.conf",
    "prod_template.conf",
):
    source = template_dir / filename
    assert source.is_file(), f"Missing NAMD template: {source}"
    copy2(source, Path(filename))

print("NAMD configuration templates are ready.")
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
## 6. Running the NAMD simulation (optional)

The three configuration files generated in Section 5 can be used to
run a complete NAMD simulation workflow.

**You do not need to install or run NAMD for this workshop.**
The commands below are provided for reference only.

If NAMD is installed, open a terminal in the `examples/workshops`
directory and run the following commands **in sequence**.

### Step 1 — Energy minimisation

```bash
namd2 +p4 outputs/tutorial_02/POPC_min.conf
```

This relaxes the initial solvated structure and generates restart files
containing coordinates, velocities and periodic-cell information.

### Step 2 — Equilibration

```bash
namd2 +p4 outputs/tutorial_02/POPC_equil.conf
```

Equilibration reads the minimisation restart files and allows the
membrane, water and ions to evolve under the specified conditions.

### Step 3 — Production

```bash
namd2 +p4 outputs/tutorial_02/POPC_prod.conf
```

Production continues from the equilibration restart files and
generates a trajectory for subsequent analysis.

### Important considerations

- The commands must be run in the order shown.
- `+p4` requests four CPU threads; adjust this for your machine.
- The short simulation lengths used here are for demonstration only.
- Scientifically meaningful membrane simulations require substantially
  longer equilibration and production runs, with appropriate validation.

**For the remainder of this workshop, we will use an existing POPC
simulation supplied with Shapespyer.** This allows everyone to explore
trajectory visualisation and analysis without waiting for MD simulations.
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
import mdtraj as md

reference_dir = Path("../NAMD_POPC_Bilayer/runs")

reference_pdb = reference_dir / "POPC-NA-CL-TIP3_bilayer.pdb"
reference_psf = reference_dir / "POPC-NA-CL-TIP3_bilayer.psf"
reference_dcd = reference_dir / "POPC-NA-CL-TIP3_bilayer_prod.dcd"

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
lipid_atoms = trajectory.topology.select("resname POPC")
lipid_trajectory = trajectory.atom_slice(lipid_atoms)

print(f"Selected {lipid_trajectory.n_atoms} atoms from 200 POPC molecules.")

# Display only the lipid bilayer
trajectory_view = nv.show_mdtraj(lipid_trajectory)
trajectory_view.clear_representations()
trajectory_view.add_ball_and_stick()
trajectory_view.center()
trajectory_view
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

For a quick workshop demonstration, we analyse every twentieth frame
of the reference trajectory.
""")

code("""
from pathlib import Path

analysis_dir = Path("outputs/tutorial_02")
analysis_dir.mkdir(parents=True, exist_ok=True)

reference_dcd = Path("../NAMD_POPC_Bilayer/runs/POPC-NA-CL-TIP3_bilayer_prod.dcd").resolve()
analysis_dcd = analysis_dir / "POPC_reference_prod.dcd"

if not analysis_dcd.exists():
    analysis_dcd.symlink_to(reference_dcd)

!ana-trajectory \\
    --inp outputs/tutorial_02/POPC_reference_prod.dcd \\
    --ref ../NAMD_POPC_Bilayer/runs/POPC-NA-CL-TIP3_bilayer.pdb \\
    --rnames POPC \\
    --wname TIP3 \\
    --dtypes nden,nsld \\
    --zbin 0.1 \\
    --freq 20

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

profile_dir = Path("outputs/tutorial_02")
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
