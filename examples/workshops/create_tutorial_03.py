from pathlib import Path
import nbformat as nbf


PSF_VALIDATION_HELPERS = '''
from collections import Counter

def read_psf(path):
    """Read atom and bond records from a standard CHARMM/NAMD PSF."""
    lines = path.read_text().splitlines()

    def section(marker):
        for index, line in enumerate(lines):
            if marker in line:
                return index, int(line.split()[0])
        raise ValueError(f'Missing PSF section: {marker}')

    atom_start, n_atoms = section('!NATOM')
    atoms = []
    for line in lines[atom_start + 1:atom_start + 1 + n_atoms]:
        fields = line.split()
        assert len(fields) >= 8, f'Invalid PSF atom record: {line}'
        atoms.append({
            'id': int(fields[0]),
            'segid': fields[1],
            'resid': fields[2],
            'resname': fields[3],
            'name': fields[4],
            'charge': float(fields[6]),
        })

    bond_start, n_bonds = section('!NBOND')
    values = []
    for line in lines[bond_start + 1:]:
        if '!' in line:
            break
        values.extend(int(value) for value in line.split())
        if len(values) >= 2 * n_bonds:
            break

    assert len(values) == 2 * n_bonds, 'Incomplete PSF bond section.'
    bonds = {
        frozenset(values[i:i + 2])
        for i in range(0, len(values), 2)
    }
    return atoms, bonds


def validate_pdb_psf(pdb_lines, psf_path):
    """Verify PDB/PSF atom counts and atom-name ordering."""
    atoms, bonds = read_psf(psf_path)
    pdb_names = [line[12:16].strip() for line in pdb_lines]
    psf_names = [atom['name'] for atom in atoms]

    assert len(pdb_names) == len(psf_names), (
        f'PDB/PSF atom-count mismatch: {len(pdb_names)} / {len(psf_names)}'
    )
    mismatches = [
        (i, pdb_name, psf_name)
        for i, (pdb_name, psf_name) in
        enumerate(zip(pdb_names, psf_names), start=1)
        if pdb_name != psf_name
    ]
    assert not mismatches, f'PDB/PSF atom-name mismatches: {mismatches[:5]}'
    return atoms, bonds


def count_residues(atoms):
    """Count distinct residues using PSF segment and residue IDs."""
    residues = {
        (atom['segid'], atom['resid'], atom['resname'])
        for atom in atoms
    }
    return Counter(resname for _, _, resname in residues)
'''


# Rebuild Tutorial 3 from the reviewed workshop cells.
workshop_dir = Path(__file__).resolve().parent
notebook_path = workshop_dir / "03_Building_and_Preparing_a_Membrane_Protein_System.ipynb"
nb = nbf.v4.new_notebook()
nb.metadata = {'kernelspec': {'display_name': 'Python 3', 'language': 'python', 'name': 'python3'}, 'language_info': {'name': 'python'}}
nb.cells.append(nbf.v4.new_markdown_cell('# Tutorial 3 — Building and Preparing a Membrane–Protein System with Shapespyer\n\n## Learning objectives\n\nBy the end of this tutorial, you will be able to:\n\n1. Insert a membrane protein into a POPC lipid bilayer using Shapespyer.\n2. Identify and reconstruct missing protein residues before simulation.\n3. Prepare a protein–lipid system and generate a CHARMM-compatible PSF topology.\n4. Solvate and ionise the combined system.\n5. Understand the protein-aware minimisation and equilibration workflow in NAMD.\n\n**Requirements:** Shapespyer, Jupyter, and the molecular visualisation tools used in Tutorials 1 and 2. Protein reconstruction requires PDBFixer through the established preparation workflow.\n\n**Working directory:** Run this notebook from `examples/workshops/`.\n\n**Status:** Workshop draft with executable preparation, validation and NAMD configuration cells; the complete notebook has not yet been validated end-to-end.'))
nb.cells.append(nbf.v4.new_markdown_cell('## 1. Introduction\n\nIn Tutorial 1, we built a POPC lipid bilayer using Shapespyer. In Tutorial 2, we prepared a lipid-only membrane for molecular dynamics (MD), including PSF generation, solvation, ion addition, and NAMD configuration.\n\nReal biological membranes also contain **membrane proteins**, which carry out functions such as transport, signalling, and energy conversion. Simulating a membrane protein requires us to prepare **both** the protein and its surrounding lipid environment. This adds several challenges beyond a lipid-only system: placing the protein correctly, checking its sequence and missing atoms, preventing unfavourable protein–lipid contacts, and choosing a staged equilibration protocol.\n\nIn this tutorial, our example is **apo-bacteriorhodopsin embedded in a POPC bilayer**. Bacteriorhodopsin is a seven-transmembrane-helix protein that, in its native retinal-bound form, uses light energy to pump protons across a membrane. **Our demonstration does not include retinal**: it is a structural preparation and MD-workflow exercise, not a simulation of light-driven proton pumping.\n\nWe will build on the same Shapespyer and NAMD tools introduced earlier, rather than constructing a separate workflow from scratch.'))
nb.cells.append(nbf.v4.new_markdown_cell('## 2. Overview of the workflow\n\nWe will follow these stages:\n\n1. **Insert the protein.** Place bacteriorhodopsin within a POPC bilayer using the Shapespyer `shape` command.\n2. **Check and repair the protein.** Compare the structural sequence with the reference sequence, reconstruct missing residues, and prepare the protein for the force field.\n3. **Prepare the combined structure.** Generate the protein–lipid PDB and its PSF topology, checking atom order and peptide connectivity.\n4. **Solvate and add ions.** Add water on both sides of the membrane and introduce NaCl at a nominal concentration of 0.15 M.\n5. **Generate protein-aware NAMD configurations.** Use `namd-setup-equil --protein-equil` for staged minimisation, two equilibration stages, and production.\n6. **Inspect the results.** Visualise the prepared structure and use precomputed reference results from a short validated test run to illustrate basic simulation checks.\n\n**Why two equilibration stages?** The initial protocol restrains the lipid phosphorus atoms and protein backbone while the surroundings relax. A second equilibration stage releases the protein backbone restraints while retaining the lipid phosphorus restraints. Production is unrestrained. These stages help avoid introducing all degrees of freedom simultaneously; they do not guarantee a physically equilibrated system.'))
nb.cells.append(nbf.v4.new_markdown_cell('## 3. Our example system\n\nThe prepared test system contains:\n\n| Component | Quantity |\n|---|---:|\n| POPC lipids | 200 |\n| Protein residues | 227 |\n| TIP3 water molecules | 11,337 |\n| Sodium ions (SOD) | 31 |\n| Chloride ions (CLA) | 31 |\n| Total atoms | 64,448 |\n\nThe protein was prepared from PDB **1C3W** with reference to UniProt **P02945**. Five missing residues (**TSKAE**, positions 157–161) were reconstructed before preparing the solvated system. The resulting PSF was checked for all 226 consecutive peptide bonds.\n\nThese values describe the **current prepared example**, not a guarantee that every fresh build will produce identical coordinates or solvent counts. The missing loop still requires physical assessment after minimisation and equilibration.'))
nb.cells.append(nbf.v4.new_markdown_cell('## 4. Before we begin\n\nIn the next sections we will introduce the relevant Shapespyer commands, explain their inputs and outputs, and inspect the resulting structures. As in Tutorial 2, workshop participants should not need to wait for a long MD simulation: a short live demonstration can be paired with separately supplied, matching reference results.\n\n**Validation note (9 November 2026):** The reference system successfully completed 20,000 minimisation steps, 111 ps of first-stage equilibration, 100 ps of second-stage equilibration and 100 ps of unrestrained NPT production using workshop-specific CHARMM36 water/ion parameters. The complete notebook still requires end-to-end testing; successful simulation execution does not establish physical equilibrium.\n\n**Next:** Section 5 introduces protein insertion; subsequent sections will cover protein repair and topology preparation.'))
nb.cells.append(nbf.v4.new_markdown_cell('## 5. Insert bacteriorhodopsin into a POPC bilayer\n\nWe will now use the `shape` command introduced in Tutorial 1, but supply a **protein structure** in addition to the POPC molecular template. Shapespyer arranges the lipids into a bilayer and creates space for the protein according to its footprint.\n\nOur input protein is based on **PDB 1C3W**. At this stage it is the *unrepaired* structure: we will identify and reconstruct its missing five-residue segment in the next section. This initial insertion is **not yet a simulation-ready model**.\n\nFor this demonstration we use `--nside 10`, `--zsep 3.0`, and the same protein-orientation and footprint settings used for the validated Tutorial 3 preparation. The exact meaning and suitability of these parameters should be checked for other proteins.\n\n**Inputs:** `inputs/POPC.pdb` and `bacteriorhodopsin_protein.pdb`, both relative to  `examples/workshops/`. The protein input must be provided with the workshop materials; it is not generated by Tutorials 1 or 2.\n\n**Output:** an initial protein–POPC PDB in `outputs/tutorial_03/`.'))
nb.cells.append(nbf.v4.new_code_cell("from pathlib import Path\n\npopc_input = Path('inputs/POPC.pdb')\nprotein_input = Path('inputs/bacteriorhodopsin_protein.pdb')\noutput_dir_t3 = Path('outputs/tutorial_03')\noutput_dir_t3.mkdir(parents=True, exist_ok=True)\n\nassert popc_input.is_file(), f'Missing POPC template: {popc_input}'\nassert protein_input.is_file(), (\n    f'Missing protein input: {protein_input}. '\n    'Add the workshop bacteriorhodopsin_protein.pdb file before proceeding.'\n)\nprint('POPC template:', popc_input)\nprint('Protein structure:', protein_input)\nprint('Output directory:', output_dir_t3)"))
nb.cells.append(nbf.v4.new_markdown_cell('### Generate the protein-containing bilayer\n\nThe `--prot` option supplies the protein, while `--prot-footprint circle` defines the shape used to make room for it in the lipid assembly. `--alpha`, `--theta` and `--prot-zshift` control the initial protein placement and orientation. We use the parameters from the development run rather than assuming they are universally appropriate.\n\n**Note:** Protein insertion removes lipids from the protein footprint; the resulting structure must be inspected for steric clashes and correct orientation. We will prepare the protein and repair the missing loop *after* this insertion step.'))
nb.cells.append(nbf.v4.new_code_cell('!shape -v --dio=inputs,outputs/tutorial_03 -i POPC.pdb -o bacteriorhodopsin_POPC -x .pdb -r POPC -s bilayer --zsep 3.0 --nside 10 --prot inputs/bacteriorhodopsin_protein.pdb --alpha 0 --theta 90 --prot-zshift 0.0 --prot-lipid-ratio 0.005 --prot-footprint circle'))
nb.cells.append(nbf.v4.new_markdown_cell('### Locate and visualise the inserted system\n\nWe will use **NGLView**, as in Tutorials 1 and 2, to examine the protein in the membrane. Lipids are shown separately from the protein so that you can assess its orientation and placement.\n\nLook for the seven transmembrane helices, the two lipid leaflets and any obvious protein–lipid overlap. Visual inspection is useful but does **not** replace quantitative contact checks.'))
nb.cells.append(nbf.v4.new_code_cell("import nglview as nv\n\ninserted_candidates = sorted(output_dir_t3.glob('bacteriorhodopsin_POPC*bilayer*.pdb'))\nassert len(inserted_candidates) == 1, (\n    f'Expected one inserted bilayer PDB, found {len(inserted_candidates)}: '\n    f'{inserted_candidates}'\n)\ninserted_pdb = inserted_candidates[0]\nprint('Inserted structure:', inserted_pdb)\n\nview = nv.show_structure_file(str(inserted_pdb))\nview.clear_representations()\nview.add_cartoon(selection='protein', color='spectrum')\nview.add_licorice(selection='POPC', color='element', radius_scale=0.45)\nview.center()\nview"))
nb.cells.append(nbf.v4.new_markdown_cell('### Check the initial system\n\nIn the development run, this step produced a bilayer containing **200 POPC molecules** and an inserted bacteriorhodopsin structure. Your output should be inspected rather than assumed identical.\n\n**Discussion:** Why is it important to insert the protein *before* reconstructing the missing loop? In our workflow, loop reconstruction was performed on the already-inserted protein so its geometry could be checked against the surrounding lipids.\n\n**Next:** Extract the inserted protein, compare its sequence with UniProt P02945, and reconstruct residues 157–161 (`TSKAE`). These operations will be developed in Section 6; do not treat this initial structure as ready for NAMD.'))
nb.cells.append(nbf.v4.new_markdown_cell('## 6. Identify and reconstruct the missing protein loop\n\nAn experimentally determined protein structure may not contain every residue in the biological sequence. Missing residues are particularly important for membrane-protein simulations because an incomplete loop can leave an artificial break in the peptide backbone.\n\nOur starting structure is based on **PDB 1C3W**. Comparing its deposited sequence with **UniProt P02945** revealed a missing five-residue segment, **TSKAE (residues 157–161)**, between PHE156 and SER162. This was not detected automatically by PDBFixer: the residues are absent from the deposited sequence information as well as the coordinates.\n\nWe will extract the protein **after insertion**, inspect its sequence, reconstruct the missing segment with PDBFixer, and examine the resulting loop in the membrane. This is an example-specific repair, **not** a generic algorithm for discovering sequence deletions.'))
nb.cells.append(nbf.v4.new_markdown_cell("### 6.1 Extract the inserted protein\n\nKeep only protein coordinate records from the combined PDB, preserving their original coordinates. We use the protein residue names rather than relying on the PDB chain identifier (which may be absent or changed by the builder). The extraction also avoids copying the bilayer's `CRYST1` header as though it belonged to an isolated protein."))
nb.cells.append(nbf.v4.new_code_cell("from pathlib import Path\n\nprotein_resnames = {\n    'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS',\n    'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP',\n    'TYR', 'VAL', 'HSD', 'HSE', 'HSP'\n}\ninserted_protein = output_dir_t3 / 'bacteriorhodopsin_inserted.pdb'\nprotein_lines = [\n    line for line in inserted_pdb.read_text().splitlines()\n    if line.startswith(('ATOM  ', 'HETATM'))\n        and len(line.split()) >= 5\n    and line.split()[3] in protein_resnames\n]\nassert protein_lines, 'No protein atoms found: inspect the inserted PDB naming.'\ninserted_protein.write_text('\\n'.join(line[:17] + line[18:] for line in protein_lines) + '\\nEND\\n')\nprint('Extracted protein atoms:', len(protein_lines))\nprint('Saved:', inserted_protein)"))
nb.cells.append(nbf.v4.new_markdown_cell('### 6.2 Inspect the sequence gap\n\n**Reference-sequence alignment is an essential prerequisite.** PDBFixer can fill missing residues reported by the structure, but it cannot infer a deletion that is also absent from the deposited sequence. For this particular 1C3W-based input, our prior comparison with UniProt P02945 identified the missing `TSKAE` segment.\n\nThe following cell lists the protein residues present in the extracted PDB. Check their numbering and sequence against the reference before attempting any repair; PDB residue identifiers and zero-based PDBFixer insertion indices are **not interchangeable**.'))
nb.cells.append(nbf.v4.new_code_cell("three_to_one = {\n    'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q',\n    'GLU':'E','GLY':'G','HIS':'H','HSD':'H','HSE':'H','HSP':'H',\n    'ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P',\n    'SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'\n}\nresidues = []\nseen = set()\nfor line in protein_lines:\n    key = (line[21:22], line[22:26].strip(), line[26:27], line[18:21].strip())\n    if key not in seen:\n        seen.add(key)\n        residues.append(key)\nprint('Residues found:', len(residues))\nprint('Extracted sequence:')\nprint(''.join(three_to_one.get(r[3], 'X') for r in residues))\nprint('\\nCheck the sequence against UniProt P02945; expected missing segment: TSKAE.')"))
nb.cells.append(nbf.v4.new_markdown_cell("### 6.3 Reconstruct the five missing residues with PDBFixer\n\nIn the development workflow, we loaded the **inserted protein** with PDBFixer and explicitly supplied `['THR', 'SER', 'LYS', 'ALA', 'GLU']` at insertion key `(0, 152)`. This key was determined for that **specific extracted structure**; it is **not** the biological residue number and must not be reused blindly on another PDB.\n\nThe cell below is guarded: it checks the chain count and the residues immediately around the proposed insertion index. If those checks fail, stop and inspect the structure and reference alignment rather than forcing a loop into the wrong location. PDBFixer builds an initial geometry; it does not establish that the loop is physically relaxed."))
nb.cells.append(nbf.v4.new_code_cell("from pdbfixer import PDBFixer\nfrom openmm.app import PDBFile\n\nfixer = PDBFixer(filename=str(inserted_protein))\nchains = list(fixer.topology.chains())\nassert len(chains) == 1, (\n    f'Expected one protein chain; found {len(chains)}. '\n    'Inspect the input before choosing a PDBFixer insertion key.'\n)\nchain_residues = list(chains[0].residues())\ninsertion_index = 152  # verified only for the original 1C3W-derived input\nassert len(chain_residues) > insertion_index\nbefore = chain_residues[insertion_index - 1]\nafter = chain_residues[insertion_index]\nprint('Residues adjacent to insertion:', before, after)\nassert before.name == 'PHE' and after.name == 'SER', (\n    'The expected PHE/SER junction was not found. '\n    'Recheck the sequence alignment and insertion index.'\n)\n\nfixer.findMissingResidues()\nassert not fixer.missingResidues, (\n    'Additional missing residues detected; inspect them before proceeding.'\n)\nfixer.missingResidues[(0, insertion_index)] = [\n    'THR', 'SER', 'LYS', 'ALA', 'GLU'\n]\nfixer.findMissingAtoms()\nfixer.addMissingAtoms()\n\nreconstructed_pdb = output_dir_t3 / 'bacteriorhodopsin_loop_reconstructed.pdb'\nwith reconstructed_pdb.open('w') as handle:\n    PDBFile.writeFile(fixer.topology, fixer.positions, handle, keepIds=True)\nprint('Reconstructed protein:', reconstructed_pdb)\nprint('Residues after repair:', sum(1 for _ in fixer.topology.residues()))"))
nb.cells.append(nbf.v4.new_markdown_cell('### 6.4 Visualise and assess the reconstructed loop\n\nVisualise the reconstructed protein and compare it with the initial structure. In our development checks, the inserted loop had **no heavy-atom contacts closer than 3 Å to POPC** (minimum separation approximately **5.38 Å**), and the resulting topology contained all **226 consecutive peptide bonds** after subsequent PSF generation. These results apply to the previously prepared example, **not automatically to this fresh run**.\n\n**Discussion:** Why does a plausible-looking loop still require minimisation and structural checks? Think about peptide geometry, local strain, steric contacts and the surrounding lipid environment.\n\n**Next:** use `namd-prepare-protein` to prepare the reconstructed protein, merge it back with the POPC coordinates while preserving atom order, and generate the combined PSF. We will cover those steps in Section 7.'))
nb.cells.append(nbf.v4.new_code_cell("repaired_view = nv.show_structure_file(str(reconstructed_pdb))\nrepaired_view.clear_representations()\nrepaired_view.add_cartoon(color='spectrum')\nrepaired_view.add_licorice(selection='protein', radius_scale=0.4)\nrepaired_view.center()\nrepaired_view"))
nb.cells.append(nbf.v4.new_markdown_cell('## 7. Prepare the protein and build the protein–lipid topology\n\nThe reconstructed loop is only an initial structural model. Before NAMD can use the system, we must prepare the protein for the selected force field, combine it with the POPC coordinates, and generate a matching **PDB/PSF pair**. The PSF describes atom types, charges and molecular connectivity; the PDB supplies coordinates.\n\nIn this section we will:\n\n1. Prepare the reconstructed bacteriorhodopsin using `namd-prepare-protein` at pH 7.0.\n2. Merge the prepared protein and POPC coordinates, without accidentally duplicating the unrepaired protein.\n3. Generate a CHARMM-compatible PSF using `namd-setup-psf`.\n4. Check atom counts, atom ordering and peptide connectivity.\n\n**Important:** We use the **reconstructed** protein from Section 6, not the original extracted protein. The following is a reproducible workshop draft; the precise commands and topology must still be validated end-to-end in the notebook environment.'))
nb.cells.append(nbf.v4.new_markdown_cell('### 7.1 Prepare the reconstructed protein\n\n`namd-prepare-protein` applies the protein-preparation workflow (including protonation choices) to the repaired protein. The example uses **pH 7.0**. Review any warnings and protonation choices, particularly for a membrane protein with buried ionisable residues. For bacteriorhodopsin, this is a workflow demonstration, not a validated functional protonation model.\n\nThe command writes the prepared protein to `outputs/tutorial_03/`.'))
nb.cells.append(nbf.v4.new_code_cell("prepared_protein = output_dir_t3 / 'bacteriorhodopsin_loop_prepared.pdb'\nassert reconstructed_pdb.is_file(), f'Missing reconstructed protein: {reconstructed_pdb}'\nprint('Input:', reconstructed_pdb)\nprint('Prepared protein output:', prepared_protein)"))
nb.cells.append(nbf.v4.new_code_cell('!namd-prepare-protein -i {reconstructed_pdb} -o {prepared_protein} --ph 7.0'))
nb.cells.append(nbf.v4.new_markdown_cell('### 7.2 Combine the prepared protein with the POPC bilayer\n\nThe initial Shapespyer output already contains **both** protein and lipids. We therefore retain only the **POPC** records from that structure and replace its original protein with the newly prepared protein.\n\nThe simple PDB merge below assumes the workshop input contains only one protein and POPC (no additional cofactors or other components). It preserves the atom records and coordinates but gives the protein and lipid residues distinct chain identifiers. **Do not use this approach for a system with additional molecular species without adapting the selection.**\n\nWe also check that the prepared protein is present and that the merged PDB contains exactly the expected number of POPC residues.'))
nb.cells.append(nbf.v4.new_code_cell("from collections import Counter\n\nassert prepared_protein.is_file(), f'Missing prepared protein: {prepared_protein}'\nassert inserted_pdb.is_file(), f'Missing insertion output: {inserted_pdb}'\n\n# Use only coordinate records; avoid carrying duplicate END/TER/CONECT records.\ndef pdb_atom_lines(path):\n    return [line for line in path.read_text().splitlines()\n            if line.startswith(('ATOM  ', 'HETATM'))]\n\nprotein_atoms = pdb_atom_lines(prepared_protein)\nlipid_atoms = [line for line in pdb_atom_lines(inserted_pdb)\n               if line.split()[3] == 'POPC']\nassert protein_atoms and lipid_atoms, 'Missing protein or POPC atoms.'\nassert all(line.split()[3] != 'POPC' for line in protein_atoms), (\n    'Prepared protein unexpectedly contains POPC atoms.'\n)\n\n# Count unique lipid residues by the original PDB residue identifier.\nlipid_residues = {(line[21], line[22:27]) for line in lipid_atoms}\nprint('Prepared protein atoms:', len(protein_atoms))\nprint('POPC atoms:', len(lipid_atoms))\nprint('POPC residues:', len(lipid_residues))\nassert len(lipid_residues) == 200, (\n    'Expected 200 POPC residues in the reference build. '\n    'Inspect your actual build before proceeding.'\n)\n\n# Renumber serials and keep protein/lipid chain IDs distinct.\n# Protein first, then POPC: PSF generation will use this exact PDB order.\ncombined_atoms = []\nfor serial, (line, chain_id) in enumerate(\n    [(line, 'A') for line in protein_atoms] +\n    [(line, 'L') for line in lipid_atoms], start=1\n):\n    assert serial <= 99999, 'PDB atom serial limit exceeded.'\n    combined_atoms.append(f'{line[:6]}{serial:5d}{line[11:21]}{chain_id}{line[22:]}')\n\ncombined_pdb = output_dir_t3 / 'bacteriorhodopsin_POPC_loop_prepared.pdb'\ncombined_pdb.write_text('\\n'.join(combined_atoms) + '\\nEND\\n')\nprint('Combined PDB:', combined_pdb)\nprint('Total coordinate atoms:', len(combined_atoms))"))
nb.cells.append(nbf.v4.new_markdown_cell('### 7.3 Generate the PSF topology\n\nUse `namd-setup-psf` on the combined coordinates. This step should identify protein and POPC residues and create a topology compatible with the parameter files. The PSF and PDB **must describe the same atoms in the same order**.\n\nInspect the command output carefully: missing residues, unknown atom names, missing topology definitions or bond errors must be resolved before solvation or simulation.'))
nb.cells.append(nbf.v4.new_code_cell("combined_psf = output_dir_t3 / 'bacteriorhodopsin_POPC_loop_prepared.psf'\n!namd-setup-psf -i {combined_pdb} -o {combined_psf}"))
nb.cells.append(nbf.v4.new_code_cell(PSF_VALIDATION_HELPERS))
nb.cells.append(nbf.v4.new_markdown_cell('### 7.4 Validate the combined PDB/PSF\n\nA successful command exit is not sufficient. Check that the atom counts agree and that the protein backbone is continuous. We use a lightweight standard-library PSF reader to inspect the generated topology and compare it with the PDB; this does not replace force-field validation or a short NAMD startup test.\n\nIn our previously prepared reference system, the protein contained **227 residues** and the final topology had **226 of 226 consecutive peptide bonds**. The checks below report the values for your newly generated system rather than assuming they match.'))
nb.cells.append(nbf.v4.new_code_cell("assert combined_psf.is_file(), f'Missing PSF: {combined_psf}'\npsf_atoms, psf_bonds = validate_pdb_psf(combined_atoms, combined_psf)\nresidue_counts = count_residues(psf_atoms)\nprotein_atoms_psf = [a for a in psf_atoms if a['resname'] in protein_resnames]\nprotein_keys = list(dict.fromkeys((a['segid'], a['resid']) for a in protein_atoms_psf))\nprint('PDB/PSF atoms:', len(combined_atoms), '/', len(psf_atoms))\nprint('POPC residues:', residue_counts['POPC'])\nprint('Protein atoms:', len(protein_atoms_psf), '| residues:', len(protein_keys))\nassert residue_counts['POPC'] == 200, 'Unexpected POPC residue count.'\nassert len(protein_keys) == 227, 'Unexpected protein residue count.'\nbackbone = {}\nfor atom in protein_atoms_psf:\n    key = (atom['segid'], atom['resid'])\n    if atom['name'] in ('C', 'N'):\n        assert atom['name'] not in backbone.setdefault(key, {}), f'Duplicate backbone atom in {key}'\n        backbone[key][atom['name']] = atom['id']\nconnected = sum(\n    frozenset((backbone[left]['C'], backbone[right]['N'])) in psf_bonds\n    for left, right in zip(protein_keys, protein_keys[1:])\n    if 'C' in backbone.get(left, {}) and 'N' in backbone.get(right, {})\n)\nprint(f'Consecutive protein C–N bonds: {connected}/{len(protein_keys)-1}')\nassert connected == 226, 'Protein peptide connectivity differs from the reference.'\nprint('Combined PDB/PSF validation passed.')"))
nb.cells.append(nbf.v4.new_markdown_cell('### 7.5 Inspect the prepared system\n\nVisualise the prepared PDB/PSF pair. Check that the protein is embedded within the membrane, that both leaflets are present and that the reconstructed loop is not obviously buried inside a lipid. A full assessment of close contacts and local geometry will be part of minimisation and equilibration.\n\n**Next — Section 8:** Solvate the protein–lipid system, add ions, regenerate the solvated PSF, and check composition before generating NAMD configurations.'))
nb.cells.append(nbf.v4.new_code_cell("import nglview as nv\nprepared_view = nv.show_file(str(combined_pdb))\nprepared_view.clear_representations()\nprepared_view.add_cartoon(selection='protein', color='spectrum')\nprepared_view.add_licorice(selection='POPC', opacity=0.45)\nprepared_view.center()\nprepared_view"))
# Section 8 — Solvation and ionisation
nb.cells.append(nbf.v4.new_markdown_cell("""## 8. Solvate and ionise the protein–POPC system

Our protein–lipid PDB/PSF pair describes a membrane in vacuum. Before running MD, we need an aqueous environment on both sides of the bilayer and ions to neutralise the system and approximate a chosen salt concentration.

We use the same `namd-solvate` tool as in Tutorial 2, but now the input includes **both POPC and bacteriorhodopsin**. For this example:

- `--layer_type bilayer` builds water layers around a membrane system.
- `--zlayer 20.0` requests 20 Å of water padding along the membrane normal (check the actual resulting box and water distribution).
- `--cation NA --anion CL` selects sodium and chloride ions.
- `--saltconc 0.15` requests a nominal **0.15 mol/L NaCl** concentration, in addition to any ions needed for charge neutralisation.

The ion number is discrete, so the achieved concentration is approximate. **Solvation changes the atom list:** regenerate the PSF from the solvated PDB rather than reusing the unsolvated PSF.

**Validation status:** The development workflow produced a neutral 64,448-atom system. The new notebook cells below have not yet been executed end-to-end; treat the expected counts as reference values, not universal requirements."""))
nb.cells.append(nbf.v4.new_markdown_cell("""### 8.1 Add water and ions

The `--inp` argument takes the matching unsolvated PDB and PSF separated by a comma. Run this after Section 7 has generated and validated both files. Depending on your computer, solvation may take several minutes.

The output is written to the Tutorial 3 output directory. Keep the source PDB/PSF unchanged so you can reproduce this step."""))
nb.cells.append(nbf.v4.new_code_cell("""solvated_pdb = output_dir_t3 / 'bacteriorhodopsin_POPC_solvated.pdb'
assert combined_pdb.is_file() and combined_psf.is_file(), 'Complete Section 7 first.'
print('Input PDB:', combined_pdb)
print('Input PSF:', combined_psf)
print('Solvated PDB:', solvated_pdb)"""))
nb.cells.append(nbf.v4.new_code_cell("""!namd-solvate --inp {combined_pdb},{combined_psf} --layer_type bilayer --out {solvated_pdb} --zlayer 20.0 --cation NA --anion CL --saltconc 0.15"""))
nb.cells.append(nbf.v4.new_markdown_cell("""### 8.2 Regenerate the solvated PSF

Water and ions must be represented in the topology, with the same atom ordering as the new coordinates. Use `namd-setup-psf` on the **solvated** PDB. Review the output for unknown residues, topology errors and malformed PDB records before continuing.

In the development run, one PDB-format issue arose when residue numbers exceeded the four-column PDB limit; do not silently ignore parsing warnings."""))
nb.cells.append(nbf.v4.new_code_cell("""solvated_psf = output_dir_t3 / 'bacteriorhodopsin_POPC_solvated.psf'
assert solvated_pdb.is_file(), f'Missing solvated PDB: {solvated_pdb}'
!namd-setup-psf -i {solvated_pdb} -o {solvated_psf}"""))
nb.cells.append(nbf.v4.new_markdown_cell("""### 8.3 Check the final system composition and net charge

We verify that the PDB and PSF have matching atom counts **and atom names in the same order**, and count the major molecular components. The final PSF also supplies per-atom charges, so we can calculate the net system charge.

Our reference build contained **200 POPC, 227 protein residues, 11,337 TIP3 waters, 31 SOD, 31 CLA and 64,448 atoms**. A fresh solvation can yield different water/ion counts. A neutral system should have total charge close to zero (allowing floating-point tolerance).

This structural check is necessary but not sufficient: the force-field parameter files must also load successfully in NAMD, and the minimised structure must be assessed before equilibration."""))
nb.cells.append(nbf.v4.new_code_cell("assert solvated_pdb.is_file() and solvated_psf.is_file(), 'Solvation or PSF generation did not complete.'\nsolvated_pdb_atoms = [line for line in solvated_pdb.read_text().splitlines()\n                     if line.startswith(('ATOM  ', 'HETATM'))]\nsolvated_atoms, solvated_bonds = validate_pdb_psf(solvated_pdb_atoms, solvated_psf)\nresidue_counts = count_residues(solvated_atoms)\nprotein_residue_keys = {(a['segid'], a['resid']) for a in solvated_atoms\n                        if a['resname'] in protein_resnames}\nnet_charge = sum(a['charge'] for a in solvated_atoms)\nprint('Total atoms:', len(solvated_atoms))\nprint('POPC lipids:', residue_counts['POPC'])\nprint('TIP3 waters:', residue_counts['TIP3'])\nprint('SOD ions:', residue_counts['SOD'])\nprint('CLA ions:', residue_counts['CLA'])\nprint('Protein residues:', len(protein_residue_keys))\nprint('Net PSF charge (e):', round(net_charge, 6))\nassert residue_counts['POPC'] == 200, 'Unexpected POPC count.'\nassert len(protein_residue_keys) == 227, 'Unexpected protein residue count.'\nassert residue_counts['TIP3'] > 0, 'No TIP3 waters found.'\nassert abs(net_charge) < 1e-3, 'System is not electrically neutral.'\nprint('Solvated PDB/PSF validation passed.')"))
nb.cells.append(nbf.v4.new_markdown_cell("""### 8.4 Inspect hydration and ion placement

Display the protein as a cartoon, POPC as sticks and ions as spheres. Water is initially hidden to keep the view readable; enable it when checking whether both sides of the membrane are hydrated. Check for ions inside the hydrophobic membrane core, water gaps and unusual overlaps.

**Discussion:** Why do we regenerate the PSF after solvation? What is the difference between charge neutralisation and specifying a bulk salt concentration?

**Next — Section 9:** Generate NAMD minimisation, two protein-aware equilibration stages and production configuration files. The reference equilibration and short production runs completed successfully. Longer simulations and additional structural checks are required before interpreting equilibrium properties."""))
nb.cells.append(nbf.v4.new_code_cell("""import nglview as nv
solvated_view = nv.show_file(str(solvated_pdb))
solvated_view.clear_representations()
solvated_view.add_cartoon(selection='protein', color='spectrum')
solvated_view.add_licorice(selection='POPC', opacity=0.5)
solvated_view.add_spacefill(selection='SOD or CLA', radius_scale=0.6)
# Uncomment to show water (can be slow for a large system):
# solvated_view.add_line(selection='TIP3', opacity=0.15)
solvated_view.center()
solvated_view"""))

nb.cells.append(nbf.v4.new_markdown_cell("""## 9. Generate NAMD minimisation and equilibration configurations

Our solvated protein–membrane system is now ready for the next preparation step: generating the NAMD configuration files.

Unlike a lipid-only bilayer, this system contains a membrane protein with a reconstructed loop. We therefore use a **staged equilibration protocol**, progressively releasing positional restraints.

Shapespyer provides this through the existing `namd-setup-equil` command with the optional `--protein-equil` flag.

### 9.1 The four-stage protocol

| Stage | Protein backbone | POPC phosphorus | Purpose |
|---|---|---|---|
| Minimisation | Restrained | Restrained | Relax unfavourable atomic contacts |
| Equilibration 1 | Restrained | Restrained | Relax solvent, side chains and surrounding environment |
| Equilibration 2 | Unrestrained | Restrained | Allow protein backbone relaxation |
| Production | Unrestrained | Unrestrained | Sample dynamics without positional restraints |

The positional restraints are harmonic, with `consexp 2` in the NAMD configuration. Their atom-specific coefficients are supplied through the generated `.fix` files.

The default lipid-only Shapespyer workflow remains a three-stage protocol; the additional equilibration stage is enabled only with `--protein-equil`.

**Important:** Successful minimisation and equilibration do not automatically establish physical equilibrium. Structural properties, energies and membrane dimensions must be assessed before interpreting production trajectories.

For this workshop, we will demonstrate configuration generation and a short minimisation. Longer simulations will be illustrated using separately prepared reference trajectories.
"""))

nb.cells.append(nbf.v4.new_markdown_cell("""### 9.2 Generate the four NAMD configuration files

We use `namd-setup-equil --protein-equil` to generate minimisation, two equilibration stages and production configurations.

The input structure is the solvated PDB/PSF pair created in Section 8. The `--struct` argument takes their common filename prefix, without the `.pdb` or `.psf` extension.

We save the configurations in a separate `configs/` directory. Shapespyer generates paths relative to each configuration file, so the PSF, PDB, CHARMM36 parameter files and restraint files can remain in the parent directory.

For the workshop, we request a short minimisation and retain longer equilibration and production stages for reference simulations.

**Note:** Generating these files does not execute NAMD.
"""))

nb.cells.append(nbf.v4.new_code_cell("""import subprocess
from pathlib import Path

config_dir_t3 = output_dir_t3 / 'configs'
config_dir_t3.mkdir(parents=True, exist_ok=True)

structure_root = solvated_pdb.with_suffix('')

namd_command = [
    'namd-setup-equil',
    '--struct', str(structure_root),
    '--out_min', str(config_dir_t3 / 'min.conf'),
    '--out_equil', str(config_dir_t3 / 'equil.conf'),
    '--out_equil2', str(config_dir_t3 / 'equil2.conf'),
    '--out_prod', str(config_dir_t3 / 'prod_1.conf'),
    '--protein-equil',
    '--temp', '300',
    '--steps_min', '10000',
    '--steps_equil', '100000',
    '--steps_equil2', '100000',
    '--steps_prod', '100000',
]

print('Generating NAMD configurations...')
subprocess.run(namd_command, check=True)

for filename in ('min.conf', 'equil.conf', 'equil2.conf', 'prod_1.conf'):
    path = config_dir_t3 / filename
    assert path.is_file(), f'Missing configuration: {path}'
    print('Created:', path)
"""))

nb.cells.append(nbf.v4.new_markdown_cell("""### 9.3 Validate the generated restraint files

Before running NAMD, we verify that the positional restraints target the intended atoms.

The combined restraint file should contain the protein backbone atoms (`N`, `CA`, `C`, `O`) and one phosphorus atom per POPC molecule. The lipid-only file should contain only the POPC phosphorus atoms.

NAMD reads the restraint coefficients from the PDB B-factor column. Here, `1.00` indicates a restrained atom and `0.00` an unrestrained atom.

The expected counts for our reference system are:

| Restraint file | Protein backbone | POPC phosphorus | Total |
|---|---:|---:|---:|
| Combined | 909 | 200 | 1107 |
| Lipid-only | 0 | 200 | 200 |

These counts are specific to this reference structure; other systems may have different numbers of protein and lipid atoms.
"""))

nb.cells.append(nbf.v4.new_code_cell("""from collections import Counter

def count_restraints(path):
    counts = Counter()
    with path.open() as handle:
        for line in handle:
            if not line.startswith(('ATOM  ', 'HETATM')):
                continue
            if float(line[60:66]) <= 0:
                continue

            atom = line[12:16].strip()
            residue = line[17:21].strip()
            segment = line[72:76].strip()

            if segment == 'PROT' and atom in {'N', 'CA', 'C', 'O'}:
                counts['protein_backbone'] += 1
            elif residue == 'POPC' and atom == 'P':
                counts['lipid_phosphorus'] += 1
            else:
                counts['unexpected'] += 1

    return counts

combined_fix = Path(str(structure_root) + '_lipid_protein.fix')
lipid_fix = Path(str(structure_root) + '.fix')

combined_counts = count_restraints(combined_fix)
lipid_counts = count_restraints(lipid_fix)

print('Combined restraints:', dict(combined_counts))
print('Lipid-only restraints:', dict(lipid_counts))

assert combined_counts['protein_backbone'] > 0
assert combined_counts['lipid_phosphorus'] == 200
assert combined_counts['unexpected'] == 0

assert lipid_counts['protein_backbone'] == 0
assert lipid_counts['lipid_phosphorus'] == 200
assert lipid_counts['unexpected'] == 0

print('Restraint validation passed.')
"""))

nb.cells.append(nbf.v4.new_markdown_cell("""### 9.4 Optional: Run a short NAMD minimisation

As in Tutorial 2, running NAMD is optional. The shared workshop
notebook provides `RUN_NAMD` and `namd_exe`.

For this exercise, we create a separate **100-step minimisation**
configuration from `min.conf`. This preserves the original
10,000-step configuration for longer reference simulations.

The demonstration uses the same protein-backbone and POPC-phosphorus
restraints validated in Section 9.3.

**Important:** 100 minimisation steps demonstrate the workflow;
they do not produce an equilibrated membrane–protein system.

The demonstration runs only when `RUN_NAMD = True`. Otherwise,
participants can continue to the reference trajectory analysis.
"""))

nb.cells.append(nbf.v4.new_code_cell("""import re
import subprocess

# Create a demonstration configuration without changing min.conf.
full_min_config = config_dir_t3 / 'min.conf'
demo_min_config = config_dir_t3 / 'min_demo.conf'

config_text = full_min_config.read_text()

# Replace the minimisation step count, preserving other settings.
config_text, replacements = re.subn(
    r'(?m)^(\s*minimize\s+)\d+',
    r'\g<1>100',
    config_text,
)
assert replacements == 1, (
    'Expected exactly one minimize directive in min.conf.'
)

# Use a separate output prefix to protect reference results.
config_text, output_replacements = re.subn(
    r'(?m)^(\s*outputName\s+)\S+',
    r'\g<1>min_demo',
    config_text,
)
assert output_replacements == 1, (
    'Expected exactly one outputName directive.'
)

demo_min_config.write_text(config_text)
print('Created demonstration configuration:', demo_min_config)

if globals().get('RUN_NAMD', False):
    assert namd_exe is not None and Path(namd_exe).is_file(), (
        'NAMD is not installed. Run the shared workshop setup first.'
    )

    log_file = config_dir_t3 / 'min_demo.log'
    with log_file.open('w') as log:
        result = subprocess.run(
            [str(namd_exe), '+p2', demo_min_config.name],
            cwd=config_dir_t3,
            stdout=log,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=600,
        )

    print('NAMD return code:', result.returncode)
    print('\\\\nLast 20 lines of the log:')
    print('\\\\n'.join(
        log_file.read_text(errors='replace').splitlines()[-20:]
    ))
    assert result.returncode == 0, (
        f'NAMD minimisation failed. Inspect {log_file}'
    )
else:
    print('NAMD minimisation skipped (optional exercise).')
"""))

nb.cells.append(nbf.v4.new_markdown_cell("""### 9.5 Understanding the NAMD restart sequence

The four configuration files form a sequential MD workflow:

| Configuration | Input | Output |
|---|---|---|
| `min.conf` | Initial solvated PDB/PSF | `*_min` |
| `equil.conf` | Minimisation restart | `*_equil` |
| `equil2.conf` | Equilibration 1 restart | `*_equil2` |
| `prod_1.conf` | Equilibration 2 restart | `*_prod` |

Each stage reads the preceding stage's restart files:

- `.coor` — atomic coordinates
- `.vel` — atomic velocities
- `.xsc` — periodic simulation cell

The configurations must be executed **in order**, from the `configs/`
directory, so that their relative file paths resolve correctly.

For this example, the two equilibration stages and production each
request 100,000 steps at a 1 fs timestep, corresponding to **100 ps
per stage**.

These durations are illustrative, not sufficient to establish
equilibrium or obtain converged production statistics.

**Workshop execution:** We run only the optional 100-step minimisation
demonstration. The complete staged workflow is shown for explanation,
and longer simulation results will be provided separately.

**Important:** `min_demo.conf` produces independent demonstration
output. It does not replace the full `min.conf` stage in the restart
sequence.

The generated configurations use `firsttimestep 0` for each stage.
When combining trajectories, construct a continuous time axis from
their actual step counts and timesteps rather than treating all
frames as belonging to one uninterrupted simulation clock.
"""))

nb.cells.append(nbf.v4.new_markdown_cell("""
## 10. Inspecting the simulation results

The preparation and NAMD configuration stages are now complete.
We can use reference simulation outputs to examine how the
protein–membrane system responds during equilibration.

For the workshop, these analyses use **precomputed reference data**,
so participants do not need to wait for long NAMD simulations.

We will examine:

1. Changes in the periodic simulation cell and projected membrane area.
2. Protein structural stability during equilibration.
3. The reconstructed protein loop and its membrane environment.
4. Differences between restrained equilibration and unrestrained production.

These analyses help identify potential problems, but a short,
successfully completed simulation does not establish thermodynamic
equilibrium or convergence.

### 10.1. Monitoring membrane dimensions

NAMD writes periodic-cell information to `.xst` files.
Each record contains the simulation timestep and the three
periodic-cell vectors.

The projected membrane area is calculated as

\\[
A_{xy} = |\\mathbf{a} \\times \\mathbf{b}|
\\]

where `a` and `b` are the two in-plane cell vectors.

For a membrane containing a protein, this is the **total
simulation-cell area**, not the area per lipid.
"""))
nb.cells.append(nbf.v4.new_code_cell("""
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

reference_dir = Path("outputs/tutorial_03/reference")

xst_files = {
    "Equilibration 1": reference_dir / "bacteriorhodopsin_POPC_solvated_equil_100ps.xst",
    "Equilibration 2": reference_dir / "bacteriorhodopsin_POPC_solvated_equil2_100ps.xst",
    "Production": reference_dir / "bacteriorhodopsin_POPC_solvated_prod_100ps.xst",
}

def read_xst_area(path, timestep_fs=1.0):
    data = np.loadtxt(path, comments="#", ndmin=2)

    steps = data[:, 0]
    a = data[:, 1:4]
    b = data[:, 4:7]

    area = np.linalg.norm(np.cross(a, b), axis=1)
    time_ps = (steps - steps[0]) * timestep_fs / 1000.0

    return time_ps, area

fig, ax = plt.subplots(figsize=(8, 4.5))

for label, path in xst_files.items():
    if not path.is_file():
        print(f"Reference file not available: {path}")
        continue

    time_ps, area = read_xst_area(path)
    ax.plot(time_ps, area, label=label)

ax.set_xlabel("Time within stage (ps)")
ax.set_ylabel("Projected simulation-cell area (Å²)")
ax.set_title("Membrane–protein system: equilibration and production")
ax.legend()
ax.grid(alpha=0.3)

plt.tight_layout()
plt.show()
"""))

nb.cells.append(nbf.v4.new_markdown_cell("""
#### Interpreting the membrane-area evolution

The reference simulations show two different behaviours:

- **Equilibration 1:** The projected area increases by approximately
  3.6%, indicating that the initially constructed membrane is
  undergoing substantial relaxation.
- **Equilibration 2:** After releasing the protein backbone restraints,
  the projected area fluctuates around a relatively stable value,
  without the pronounced upward trend observed during the first stage.

This suggests that the membrane is becoming more stable under the
chosen simulation conditions.

However, **100 ps is insufficient to demonstrate membrane
equilibration**. Longer simulations and additional observables,
including protein stability, lipid organisation and membrane thickness,
would be needed before drawing conclusions about equilibrium
properties.

**Discussion question:** Why is the total projected simulation-cell
area not equivalent to the area per lipid in a membrane containing
a protein?
"""))


nb.cells.append(nbf.v4.new_markdown_cell("""
### 10.2. Protein and reconstructed-loop RMSD

After the restrained equilibration stages, we ran a short **100 ps
unrestrained NPT production simulation**.

The reference RMSD values were calculated in VMD from 100 trajectory
frames, aligning each frame to the first production frame using the
protein backbone.

We compare:

- **Protein backbone RMSD:** overall structural displacement.
- **Reconstructed loop RMSD:** displacement of residues 157–161
  after the same backbone alignment.

This is a short validation example, not a converged production analysis.
"""))

nb.cells.append(nbf.v4.new_code_cell("""
import numpy as np
import matplotlib.pyplot as plt

rmsd_file = reference_dir / "bacteriorhodopsin_POPC_prod_100ps_rmsd.dat"

if rmsd_file.is_file():
    rmsd = np.loadtxt(rmsd_file, comments="#", ndmin=2)

    assert rmsd.shape[1] == 3, "Expected frame, backbone RMSD, loop RMSD"

    frames = rmsd[:, 0]
    backbone_rmsd = rmsd[:, 1]
    loop_rmsd = rmsd[:, 2]

    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(frames, backbone_rmsd, label="Protein backbone")
    ax.plot(frames, loop_rmsd, label="Reconstructed loop (157–161)")

    ax.set_xlabel("Production trajectory frame")
    ax.set_ylabel("RMSD from first production frame (Å)")
    ax.set_title("Protein RMSD during 100 ps production")
    ax.legend()
    ax.grid(alpha=0.3)
    plt.tight_layout()
    plt.show()

    print(f"Backbone mean RMSD: {backbone_rmsd.mean():.3f} Å")
    print(f"Loop mean RMSD: {loop_rmsd.mean():.3f} Å")
else:
    print(f"Reference RMSD file not available: {rmsd_file}")
"""))

nb.cells.append(nbf.v4.new_markdown_cell("""
#### Interpreting the RMSD

In the 100 ps reference production simulation:

- The mean protein-backbone RMSD was approximately **1.05 Å**.
- The mean reconstructed-loop RMSD was approximately **2.14 Å**.

The loop is more mobile than the overall backbone, which is
consistent with its reconstructed geometry and local flexibility.

These results demonstrate that the prepared system completed a short
unrestrained simulation without an obvious large backbone displacement.
They do **not** validate the reconstructed loop geometry or establish
long-term structural stability.

**Workshop takeaway:** Shapespyer prepares the molecular system;
subsequent minimisation, equilibration and validation remain essential
before interpreting physical properties.
"""))

nbf.validate(nb)
nbf.write(nb, notebook_path)
print(f"Created {notebook_path} ({len(nb.cells)} cells)")
