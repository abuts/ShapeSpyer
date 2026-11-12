"""Regression tests for protein support in the NAMD PSF generator."""

from scripts.namd_setup_psf import parse_rtf, write_psf

def test_peptide_bond_between_adjacent_residues(tmp_path):
    atoms = [
        {"index": 1, "segment": "PROA", "resid": 1, "resname": "ALA", "name": "C"},
        {"index": 2, "segment": "PROA", "resid": 2, "resname": "GLY", "name": "N"},
    ]
    residues = {
        "ALA": {
              "atoms": [("C", "C", 0.0)],
              "bonds": [("C", "+N")],
              "impropers": [],
               },
        "GLY": {"atoms": [("N", "N", 0.0)], "bonds": [], "impropers": []},
    }
    masses = {"C": 12.011, "N": 14.007}

    output = tmp_path / "peptide.psf"
    write_psf(str(output), atoms, residues, masses)

    psf = output.read_text()
    bonds_section = psf.split("!NBOND: bonds", 1)[1].split("!NTHETA:", 1)[0]

    assert bonds_section.split()[:-1] == ["1", "2"]

def test_peptide_bond_does_not_bridge_residue_gap(tmp_path):
    atoms = [
        {"index": 1, "segment": "PROA", "resid": 1, "resname": "ALA", "name": "C"},
        {"index": 2, "segment": "PROA", "resid": 5, "resname": "GLY", "name": "N"},
    ]
    residues = {
        "ALA": {
            "atoms": [("C", "C", 0.0)],
            "bonds": [("C", "+N")],
            "impropers": [],
        },
        "GLY": {
            "atoms": [("N", "N", 0.0)],
            "bonds": [],
            "impropers": [],
        },
    }
    masses = {"C": 12.011, "N": 14.007}

    output = tmp_path / "residue_gap.psf"
    write_psf(str(output), atoms, residues, masses)

    psf = output.read_text()
    bond_count = int(psf.split("!NBOND: bonds")[0].split()[-1])

    assert bond_count == 0

def test_peptide_bond_does_not_cross_segments(tmp_path):
    atoms = [
        {"index": 1, "segment": "PROA", "resid": 1, "resname": "ALA", "name": "C"},
        {"index": 2, "segment": "PROB", "resid": 2, "resname": "GLY", "name": "N"},
    ]
    residues = {
        "ALA": {
            "atoms": [("C", "C", 0.0)],
            "bonds": [("C", "+N")],
            "impropers": [],
        },
        "GLY": {
            "atoms": [("N", "N", 0.0)],
            "bonds": [],
            "impropers": [],
        },
    }
    masses = {"C": 12.011, "N": 14.007}

    output = tmp_path / "separate_segments.psf"
    write_psf(str(output), atoms, residues, masses)

    psf = output.read_text()
    bond_count = int(psf.split("!NBOND: bonds")[0].split()[-1])

    assert bond_count == 0

def test_parse_rtf_does_not_mix_patches_with_residues(tmp_path):
    rtf = tmp_path / "test.rtf"
    rtf.write_text(
        "MASS 1 NH1 14.007\n"
        "RESI ALA 0.00\n"
        "ATOM N NH1 -0.47\n"
        "PRES NTER 1.00\n"
        "ATOM HT1 NH1 0.33\n"
        "BOND HT1 N\n"
        "RESI GLY 0.00\n"
        "ATOM N NH1 -0.47\n"
    )

    residues, masses = parse_rtf([str(rtf)])

    assert set(residues) == {"ALA", "GLY"}
    assert residues["ALA"]["atoms"] == [("N", "NH1", -0.47)]
    assert residues["ALA"]["bonds"] == []
    assert residues["GLY"]["atoms"] == [("N", "NH1", -0.47)]
    assert masses["NH1"] == 14.007

def test_parse_rtf_terminal_patch_definitions(tmp_path):
    rtf = tmp_path / "patches.rtf"
    rtf.write_text(
        "MASS 1 NH3 14.007\n"
        "MASS 2 HC 1.008\n"
        "RESI ALA 0.00\n"
        "ATOM N NH3 -0.47\n"
        "PRES NTER 1.00\n"
        "ATOM N NH3 -0.30\n"
        "ATOM HT1 HC 0.33\n"
        "DELETE ATOM HN\n"
        "BOND HT1 N\n"
    )

    residues, masses, patches = parse_rtf(
        [str(rtf)], include_patches=True
    )

    assert patches["NTER"]["atoms"] == [
        ("N", "NH3", -0.30),
        ("HT1", "HC", 0.33),
    ]
    assert patches["NTER"]["bonds"] == [("HT1", "N")]
    assert patches["NTER"]["delete_atoms"] == ["HN"]
    assert residues["ALA"]["atoms"] == [("N", "NH3", -0.47)]

def test_n_terminal_patch_overrides_atom_properties(tmp_path):
    atoms = [
        {"index": 1, "segment": "PROA", "resid": 1, "resname": "ALA", "name": "N"},
        {"index": 2, "segment": "PROA", "resid": 1, "resname": "ALA", "name": "HT1"},
    ]
    residues = {
        "ALA": {
            "atoms": [("N", "NH1", -0.47)],
            "bonds": [],
            "impropers": [],
        }
    }
    patches = {
        "NTER": {
            "atoms": [("N", "NH3", -0.30), ("HT1", "HC", 0.33)],
            "bonds": [("HT1", "N")],
            "impropers": [],
            "delete_atoms": ["HN"],
        }
    }
    masses = {"NH1": 14.007, "NH3": 14.007, "HC": 1.008}

    output = tmp_path / "n_terminal.psf"
    write_psf(str(output), atoms, residues, masses, patches=patches)

    psf = output.read_text()
    atom_section = psf.split("!NATOM\n", 1)[1].split("!NBOND:", 1)[0]

    assert "NH3" in atom_section
    assert "HC" in atom_section
    assert "-0.300000" in atom_section
    assert "0.330000" in atom_section
    bond_count = int(psf.split("!NBOND: bonds")[0].split()[-1])
    assert bond_count == 1

def test_c_terminal_patch_overrides_atom_properties(tmp_path):
    atoms = [
        {"index": 1, "segment": "PROA", "resid": 1, "resname": "ALA", "name": "C"},
        {"index": 2, "segment": "PROA", "resid": 1, "resname": "ALA", "name": "OT1"},
        {"index": 3, "segment": "PROA", "resid": 1, "resname": "ALA", "name": "OT2"},
    ]
    residues = {
        "ALA": {
            "atoms": [("C", "C", 0.51)],
            "bonds": [],
            "impropers": [],
        }
    }
    patches = {
        "CTER": {
            "atoms": [
                ("C", "CC", 0.34),
                ("OT1", "OC", -0.67),
                ("OT2", "OC", -0.67),
            ],
            "bonds": [("C", "OT1"), ("C", "OT2")],
            "impropers": [],
            "delete_atoms": ["O"],
        }
    }
    masses = {"C": 12.011, "CC": 12.011, "OC": 15.999}

    output = tmp_path / "c_terminal.psf"
    write_psf(str(output), atoms, residues, masses, patches=patches)

    psf = output.read_text()
    atom_section = psf.split("!NATOM\n", 1)[1].split("!NBOND:", 1)[0]

    assert "CC" in atom_section
    assert atom_section.count("OC") == 2
    assert "0.340000" in atom_section
    assert atom_section.count("-0.670000") == 2

    bond_count = int(psf.split("!NBOND: bonds")[0].split()[-1])
    assert bond_count == 2

def test_parse_rtf_patch_impropers(tmp_path):
    rtf = tmp_path / "terminal.rtf"
    rtf.write_text(
        "MASS 1 CC 12.011\n"
        "MASS 2 OC 15.999\n"
        "RESI ALA 0.00\n"
        "ATOM C CC 0.34\n"
        "PRES CTER -1.00\n"
        "ATOM OT1 OC -0.67\n"
        "ATOM OT2 OC -0.67\n"
        "IMPR C CA OT2 OT1\n"
    )

    residues, masses, patches = parse_rtf(
        [str(rtf)], include_patches=True
    )

    assert patches["CTER"]["impropers"] == [
        ("C", "CA", "OT2", "OT1")
    ]
    assert residues["ALA"]["impropers"] == []

def test_c_terminal_patch_writes_improper(tmp_path):
    atoms = [
        {"index": 1, "segment": "PROA", "resid": 1, "resname": "ALA", "name": "C"},
        {"index": 2, "segment": "PROA", "resid": 1, "resname": "ALA", "name": "CA"},
        {"index": 3, "segment": "PROA", "resid": 1, "resname": "ALA", "name": "OT2"},
        {"index": 4, "segment": "PROA", "resid": 1, "resname": "ALA", "name": "OT1"},
    ]
    residues = {
        "ALA": {
            "atoms": [("C", "C", 0.51), ("CA", "CT1", 0.07)],
            "bonds": [],
            "impropers": [],
        }
    }
    patches = {
        "CTER": {
            "atoms": [
                ("C", "CC", 0.34),
                ("OT1", "OC", -0.67),
                ("OT2", "OC", -0.67),
            ],
            "bonds": [("C", "OT1"), ("C", "OT2")],
            "impropers": [("C", "CA", "OT2", "OT1")],
            "delete_atoms": ["O"],
        }
    }
    masses = {
        "C": 12.011,
        "CC": 12.011,
        "CT1": 12.011,
        "OC": 15.999,
    }

    output = tmp_path / "cterm_improper.psf"
    write_psf(str(output), atoms, residues, masses, patches=patches)

    psf = output.read_text()
    improper_section = psf.split("!NIMPHI: impropers\n", 1)[1]
    improper_lines = improper_section.split("\n\n", 1)[0]
    assert int(psf.split("!NIMPHI: impropers")[0].split()[-1]) == 1
    assert [int(x) for x in improper_lines.split()] == [1, 2, 3, 4]

def test_parse_rtf_cmap(tmp_path):
    rtf = tmp_path / "protein.rtf"
    rtf.write_text(
        "MASS 1 NH1 14.007\n"
        "MASS 2 CT1 12.011\n"
        "MASS 3 C 12.011\n"
        "RESI ALA 0.00\n"
        "ATOM N NH1 -0.47\n"
        "ATOM CA CT1 0.07\n"
        "ATOM C C 0.51\n"
        "CMAP -C N CA C N CA C +N\n"
    )

    residues, masses = parse_rtf([str(rtf)])

    assert residues["ALA"]["cmaps"] == [
        ("-C", "N", "CA", "C", "N", "CA", "C", "+N")
    ]

def test_write_psf_cmap_three_residues(tmp_path):
    atoms = []
    for resid in (1, 2, 3):
        for name in ("N", "CA", "C"):
            atoms.append({
                "index": len(atoms) + 1,
                "segment": "PROA",
                "resid": resid,
                "resname": "ALA",
                "name": name,
            })

    residues = {
        "ALA": {
            "atoms": [
                ("N", "NH1", -0.47),
                ("CA", "CT1", 0.07),
                ("C", "C", 0.51),
            ],
            "bonds": [("N", "CA"), ("CA", "C"), ("C", "+N")],
            "impropers": [],
            "cmaps": [
                ("-C", "N", "CA", "C", "N", "CA", "C", "+N")
            ],
        }
    }
    masses = {"NH1": 14.007, "CT1": 12.011, "C": 12.011}

    output = tmp_path / "cmap.psf"
    write_psf(str(output), atoms, residues, masses)

    psf = output.read_text()

    assert "!NCRTERM:" in psf
    cmap_section = psf.split("!NCRTERM:", 1)[1]
    assert [int(x) for x in cmap_section.splitlines()[1].split()] == [
        3, 4, 5, 6, 4, 5, 6, 7
    ]

def test_write_psf_cmap_does_not_bridge_residue_gap(tmp_path):
    atoms = []
    for resid in (1, 2, 4):
        for name in ("N", "CA", "C"):
            atoms.append({
                "index": len(atoms) + 1,
                "segment": "PROA",
                "resid": resid,
                "resname": "ALA",
                "name": name,
            })

    residues = {
        "ALA": {
            "atoms": [
                ("N", "NH1", -0.47),
                ("CA", "CT1", 0.07),
                ("C", "C", 0.51),
            ],
            "bonds": [("N", "CA"), ("CA", "C"), ("C", "+N")],
            "impropers": [],
            "cmaps": [
                ("-C", "N", "CA", "C", "N", "CA", "C", "+N")
            ],
        }
    }
    masses = {"NH1": 14.007, "CT1": 12.011, "C": 12.011}

    output = tmp_path / "cmap_gap.psf"
    write_psf(str(output), atoms, residues, masses)

    psf = output.read_text()

    assert "!NCRTERM:" in psf
    assert int(psf.split("!NCRTERM:")[0].split()[-1]) == 0

def test_write_psf_cmap_does_not_cross_segments(tmp_path):
    atoms = []
    for segment, resid in (("PROA", 1), ("PROB", 2), ("PROA", 3)):
        for name in ("N", "CA", "C"):
            atoms.append({
                "index": len(atoms) + 1,
                "segment": segment,
                "resid": resid,
                "resname": "ALA",
                "name": name,
            })

    residues = {
        "ALA": {
            "atoms": [
                ("N", "NH1", -0.47),
                ("CA", "CT1", 0.07),
                ("C", "C", 0.51),
            ],
            "bonds": [("N", "CA"), ("CA", "C"), ("C", "+N")],
            "impropers": [],
            "cmaps": [
                ("-C", "N", "CA", "C", "N", "CA", "C", "+N")
            ],
        }
    }
    masses = {"NH1": 14.007, "CT1": 12.011, "C": 12.011}

    output = tmp_path / "cmap_segments.psf"
    write_psf(str(output), atoms, residues, masses)

    psf = output.read_text()

    assert int(psf.split("!NCRTERM:")[0].split()[-1]) == 0

def test_parse_pdb_assigns_default_segment(tmp_path):
    from scripts.namd_setup_psf import parse_pdb

    pdb_file = tmp_path / "protein.pdb"
    pdb_file.write_text(
        "ATOM      1  N   ALA A   1      10.000  11.000  12.000  1.00  0.00           N\n"
        "END\n"
    )

    atoms = parse_pdb(str(pdb_file))

    assert len(atoms) == 1
    assert atoms[0]["segment"] == "PROT"



def test_parse_pdb_infers_lipid_and_protein_segments(tmp_path):
    from scripts.namd_setup_psf import parse_pdb

    pdb = tmp_path / "mixed.pdb"
    pdb.write_text(
        f"{'ATOM':<6}{1:5d} {'N':4s} {'POPC':4s} {1:4d}    "
        f"{0.0:8.3f}{0.0:8.3f}{0.0:8.3f}\n"
        f"{'ATOM':<6}{2:5d} {'N':4s} {'ALA':4s} {1:4d}    "
        f"{1.0:8.3f}{0.0:8.3f}{0.0:8.3f}\n"
    )

    atoms = parse_pdb(str(pdb), lipid_names={"POPC"})

    assert [atom["segment"] for atom in atoms] == ["POPC", "PROT"]


def test_parse_pdb_preserves_explicit_segment(tmp_path):
    from scripts.namd_setup_psf import parse_pdb

    pdb = tmp_path / "explicit.pdb"
    line = (
        f"{'ATOM':<6}{1:5d} {'N':4s} {'POPC':4s} {1:4d}    "
        f"{0.0:8.3f}{0.0:8.3f}{0.0:8.3f}"
    )
    pdb.write_text(line.ljust(72) + "MEMB\n")

    atoms = parse_pdb(str(pdb))

    assert atoms[0]["segment"] == "MEMB"



def test_terminal_patch_does_not_modify_lipid(tmp_path):
    atoms = [
        {"index": 1, "segment": "POPC", "resid": 1,
         "resname": "POPC", "name": "N"},
        {"index": 2, "segment": "PROT", "resid": 5,
         "resname": "ALA", "name": "N"},
    ]
    residues = {
        "POPC": {
            "atoms": [("N", "NTL", -0.20)],
            "bonds": [], "impropers": [],
        },
        "ALA": {
            "atoms": [("N", "NH1", -0.47)],
            "bonds": [], "impropers": [],
        },
    }
    patches = {
        "NTER": {
            "atoms": [("N", "NH3", -0.30)],
            "bonds": [], "impropers": [],
        },
    }
    masses = {"NTL": 14.007, "NH1": 14.007, "NH3": 14.007}

    output = tmp_path / "mixed_terminal.psf"
    write_psf(str(output), atoms, residues, masses, patches=patches)

    section = output.read_text().split("!NATOM\n", 1)[1].split("!NBOND:", 1)[0]
    lipid_line = next(line for line in section.splitlines() if "POPC" in line)
    protein_line = next(line for line in section.splitlines() if "PROT" in line)

    assert "NTL" in lipid_line
    assert "-0.200000" in lipid_line
    assert "NH3" in protein_line
    assert "-0.300000" in protein_line
