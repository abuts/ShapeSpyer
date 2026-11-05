
from pathlib import Path
import nbformat as nbf

# The workshop notebook and its input files live together.
workshop_dir = Path(__file__).resolve().parent
notebook_path = workshop_dir / "01_Building_a_POPC_Bilayer.ipynb"

nb = nbf.v4.new_notebook()
cells = []

def markdown(text):
    cells.append(nbf.v4.new_markdown_cell(text.strip()))

def code(text):
    cells.append(nbf.v4.new_code_cell(text.strip()))


markdown("""
# Tutorial 1 — Building a POPC Bilayer with Shapespyer

## Learning objectives

By the end of this tutorial, you will be able to:

1. Inspect the molecular template for a POPC lipid.
2. Generate a lipid bilayer using Shapespyer.
3. Visualise the generated membrane in three dimensions.
4. Explore how the number of lipids affects the membrane structure.

**Requirements:** Shapespyer, Jupyter, NumPy, nglview and ipywidgets.

**Working directory:** Run this notebook from `examples/workshops/`.
""")

markdown("""
## Environment setup

This tutorial can run locally or in Google Colab.

**Google Colab:** Run the setup cell below to install Shapespyer
and download the POPC molecular template.

**Local Jupyter:** Use your existing Shapespyer environment and
run the notebook from `examples/workshops/`.
""")

code("""
import sys
import subprocess
from pathlib import Path
from urllib.request import urlretrieve

IN_COLAB = "google.colab" in sys.modules

if IN_COLAB:
    print("Google Colab detected. Installing Shapespyer...")

    subprocess.check_call([
        sys.executable, "-m", "pip", "install",
        "git+https://gitlab.com/simnavi/shapespyer.git@workshop-tutorials",
        "nglview", "ipywidgets"
    ])

    # Enable Colab's custom widget manager for NGLView.
    from google.colab import output
    output.enable_custom_widget_manager()

    Path("inputs").mkdir(exist_ok=True)

    popc_url = (
        "https://gitlab.com/simnavi/shapespyer/-/raw/"
        "workshop-tutorials/examples/workshops/inputs/POPC.pdb"
    )

    urlretrieve(popc_url, "inputs/POPC.pdb")

else:
    print("Local Jupyter environment detected.")

assert Path("inputs/POPC.pdb").is_file(), (
    "POPC.pdb not found. Check the workshop input directory."
)

print("Workshop environment ready.")
""")

markdown("""
## 1. Introduction

POPC (1-palmitoyl-2-oleoyl-sn-glycero-3-phosphocholine) is a
zwitterionic phospholipid commonly used to model mammalian cell membranes.

A lipid bilayer consists of two leaflets. The hydrophilic headgroups
face the surrounding aqueous environment, while the hydrophobic
tails point towards the membrane interior.

Shapespyer can generate the initial coordinates of a bilayer by
arranging copies of a molecular template into the requested geometry.

In this tutorial, we will use the supplied `POPC.pdb` structure.
""")

markdown("""
## 2. Inspect the input molecule

The file `inputs/POPC.pdb` contains the coordinates of a POPC molecule.

We will first check that the file exists and inspect its contents.
""")

code("""
from pathlib import Path
import subprocess

import nglview as nv

input_file = Path("inputs/POPC.pdb")
output_dir = Path("outputs/tutorial_01")
output_dir.mkdir(parents=True, exist_ok=True)

assert input_file.is_file(), f"Missing input file: {input_file}"

print("Input:", input_file)
print("File size:", input_file.stat().st_size, "bytes")
print("\\nFirst ten lines:")

print("\\n".join(input_file.read_text().splitlines()[:10]))
""")

markdown("""
### Visualise the POPC molecule

The interactive viewer allows you to rotate and zoom in on the
molecular structure.
""")

code("""
view = nv.show_structure_file(str(input_file))
view
""")

markdown("""
## 3. Generate a POPC bilayer

We will now use the Shapespyer command-line interface.

The main options are:

- `--dio`: input and output directories.
- `-i`: input molecular template.
- `-o`: output file basename.
- `-x`: output format.
- `-s`: requested geometry.
- `-r`: lipid residue name.
- `--nside`: controls the number of molecules along each side.
- `--origin`: method used to position the molecular template.

The command below uses `--nside 10`, following the original
Shapespyer POPC example.
""")


code("""
!shape --dio=inputs,outputs/tutorial_01 -i POPC.pdb -o config -x .pdb -s bilayer -r POPC --nside 10 --origin cog
""")

markdown("""
## 4. Inspect the generated bilayer

Shapespyer writes the molecular coordinates into a PDB file.

Let's locate the output and inspect the structure.
""")

code("""
generated_files = sorted(output_dir.glob("config*bilayer*.pdb"))

if not generated_files:
    raise FileNotFoundError(
        f"No generated bilayer PDB found in {output_dir}"
    )

bilayer_file = generated_files[0]
print("Generated structure:", bilayer_file)

view = nv.show_structure_file(str(bilayer_file))
view
""")

markdown("""
## 5. Check the number of lipids

We can count the POPC residues in the generated PDB structure.

This gives us a simple way to check the output before moving
on to simulation preparation.
""")

code("""
residues = set()

with bilayer_file.open() as handle:
    for line in handle:
        if line.startswith(("ATOM  ", "HETATM")):
            if line[17:21].strip() == "POPC":
                residues.add(
                    (line[21:22], line[22:26].strip(), line[26:27])
                )

print("Number of POPC residues:", len(residues))
""")

markdown("""
## 6. Hands-on exercise

Now modify the bilayer size.

**Exercise A:** Change `--nside 10` to `--nside 6`, and change
the output basename from `config` to `config_small`.

**Exercise B:** Generate a larger bilayer using `--nside 12`
and the output basename `config_large`.

For each structure:

1. Visualise the bilayer.
2. Count the POPC molecules.
3. Compare the approximate lateral dimensions.
4. Discuss how changing the bilayer size might affect
   the computational cost of an MD simulation.

**Question:** Does changing `--nside` affect only the number
of lipids, or also the dimensions of the generated membrane?
""")


code("""
# Exercise A — Generate a smaller POPC bilayer
# 6 × 6 lipids per leaflet = 72 POPC molecules

!shape --dio=inputs,outputs/tutorial_01 -i POPC.pdb -o config_small -x .pdb -s bilayer -r POPC --nside 6 --origin cog
""")

markdown("""
## 7. Summary

You have now:

- Inspected a POPC molecular template.
- Generated a lipid bilayer with Shapespyer.
- Visualised the resulting structure.
- Explored how bilayer size can be controlled.

**Next tutorial:** Preparing the bilayer for NAMD simulation,
including PSF generation, solvation, ion addition and
simulation input files.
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
