import math
from pathlib import Path
from typing import Any

import nglview
import pytest
from typeguard import TypeCheckError

from shapes.project.species import (
    Buffer,
    BufferComponent,
    BufferComponents,
    Component,
    Components,
    Ion,
    Lipid,
    Salt,
    Solvent,
    Species,
    Surfactant,
)


class TestSpecies:
    def test_structure_file_path(self, tmp_path: Path):
        """Of the files a species holds, the one with a structure suffix is its structure."""
        structure = tmp_path / "MOL.gro"
        structure.write_text("placeholder")
        topology = tmp_path / "MOL.itp"
        topology.write_text("placeholder")
        species = Species(name="MOL", paths=[topology, structure])

        assert species.structure_file_path == structure

    def test_topology_file_path(self, tmp_path: Path):
        """Of the files a species holds, the one with the .itp suffix is its topology."""
        structure = tmp_path / "MOL.gro"
        structure.write_text("placeholder")
        topology = tmp_path / "MOL.itp"
        topology.write_text("placeholder")
        species = Species(name="MOL", paths=[structure, topology])

        assert species.topology_file_path == topology

    @pytest.mark.parametrize(
        ("names", "expected"),
        [
            (["MOL.gro"], "MOL.gro"),
            (["MOL.pdb", "MOL.gro"], "MOL.gro"),
            (["MOL.pdb"], "MOL.pdb"),
            (["MOL.xyz"], "MOL.xyz"),
            (["a.pdb", "MOL.gro", "b.pdb"], "MOL.gro"),
            (["MOL.itp"], None),
        ],
    )
    def test_structure_file_path_by_preference(
            self, tmp_path: Path, names: list[str], expected: str | None,
        ):
        """The first structure suffix held decides; files of later suffixes are ignored."""
        paths = [tmp_path / name for name in names]
        for path in paths:
            path.write_text("placeholder")
        species = Species(name="MOL", paths=paths)

        picked = species.structure_file_path

        assert (picked.name if picked else None) == expected

    def test_topology_file_path_none_without_itp(self, tmp_path: Path):
        structure = tmp_path / "MOL.gro"
        structure.write_text("placeholder")
        species = Species(name="MOL", paths=[structure])

        assert species.topology_file_path is None

    @pytest.mark.parametrize(
        ("names", "attribute"),
        [
            (["MOL.gro", "old.gro"], "structure_file_path"),
            (["MOL.itp", "posre.itp"], "topology_file_path"),
        ],
    )
    def test_several_files_of_the_suffix_are_refused(
            self, tmp_path: Path, names: list[str], attribute: str,
        ):
        """Two files of the suffix that decides are refused, naming both."""
        paths = [tmp_path / name for name in names]
        for path in paths:
            path.write_text("placeholder")
        species = Species(name="MOL", paths=paths)

        with pytest.raises(ValueError, match="MOL holds several") as error:
            getattr(species, attribute)

        assert all(name in str(error.value) for name in names)


class TestSpeciesCharge:
    """Tests for Species.charge."""

    def test_sums_atoms(self, tmp_path: Path):
        """The charge is the sum of the charge column of the atoms section.

        The comment lines and the qtot remarks hold numbers too, and so does the bonds
        section; none of them is counted.
        """
        topology = tmp_path / "MOL.itp"
        topology.write_text(
            "; a made-up anion\n"
            "[ moleculetype ]\n"
            "; name  nrexcl\n"
            "MOL     3\n"
            "\n"
            "[ atoms ]\n"
            "; nr  type  resnr  residue  atom  cgnr  charge  mass\n"
            "   1    SL      1      MOL    S1     1   1.330  32.060   ; qtot  1.330\n"
            "   2   O2L      1      MOL    O1     2  -0.650  15.999   ; qtot  0.680\n"
            "   3   O2L      1      MOL    O2     3  -1.680  15.999   ; qtot -1.000\n"
            "\n"
            "[ bonds ]\n"
            ";  ai  aj  funct\n"
            "    1   2      1\n"
            "    1   3      1\n"
        )
        species = Species(name="MOL", paths=[topology])

        assert species.charge == -1.0

    def test_without_topology_is_none(self, tmp_path: Path):
        """A species holding only a structure file has no topology to read the charge from."""
        structure = tmp_path / "MOL.gro"
        structure.write_text("placeholder")
        species = Species(name="MOL", paths=[structure])

        assert species.charge is None

    def test_neutral_is_positive_zero(self, tmp_path: Path):
        """A neutral molecule has a charge of 0.0, never -0.0.

        The three charges add up to a rounding error just below zero, which rounds to a
        negative zero unless the sign is cleared.
        """
        topology = tmp_path / "MOL.itp"
        topology.write_text(
            "[ moleculetype ]\n"
            "MOL     3\n"
            "\n"
            "[ atoms ]\n"
            "; nr  type  resnr  residue  atom  cgnr  charge  mass\n"
            "   1    OT      1      MOL    O1     1    -0.1  15.999\n"
            "   2    OT      1      MOL    O2     2    -0.2  15.999\n"
            "   3    CT      1      MOL    C1     3     0.3  12.011\n"
        )
        species = Species(name="MOL", paths=[topology])

        assert species.charge == 0.0
        assert math.copysign(1.0, species.charge) == 1.0

    def test_malformed_atoms_line_raises(self, tmp_path: Path):
        """An atoms line cut short before the charge column is refused, not skipped.

        The first atom is complete, so skipping the second would quietly give a wrong
        charge.
        """
        topology = tmp_path / "MOL.itp"
        topology.write_text(
            "[ moleculetype ]\n"
            "MOL     3\n"
            "\n"
            "[ atoms ]\n"
            "; nr  type  resnr  residue  atom  cgnr  charge  mass\n"
            "   1    SL      1      MOL    S1     1   1.330  32.060\n"
            "   2   O2L      1      MOL    O1     2\n"
        )
        species = Species(name="MOL", paths=[topology])

        with pytest.raises(ValueError, match="Malformed"):
            species.charge

    def test_reads_molecule_named_like_species(self, tmp_path: Path):
        """Of several molecule types in one file, the one named like the species is read.

        The file holds three ions, as the ion collections shipped with force fields do.
        """
        topology = tmp_path / "ions.itp"
        topology.write_text(
            "[ moleculetype ]\n"
            "CL      1\n"
            "\n"
            "[ atoms ]\n"
            "; nr  type  resnr  residue  atom  cgnr  charge  mass\n"
            "   1    CL      1       CL    CL     1    -1.0  35.450\n"
            "\n"
            "[ moleculetype ]\n"
            "CA      1\n"
            "\n"
            "[ atoms ]\n"
            "   1    CA      1       CA    CA     1     2.0  40.080\n"
            "\n"
            "[ moleculetype ]\n"
            "BR      1\n"
            "\n"
            "[ atoms ]\n"
            "   1    BR      1       BR    BR     1    -1.0  79.900\n"
        )
        species = Species(name="CA", paths=[topology])

        assert species.charge == 2.0

    def test_single_molecule_under_other_name(self, tmp_path: Path):
        """A file with one molecule type gives its charge whatever the species is called.

        The library names sodium NAT, while a topology from elsewhere may call it NA.
        """
        topology = tmp_path / "sodium.itp"
        topology.write_text(
            "[ moleculetype ]\n"
            "NA      1\n"
            "\n"
            "[ atoms ]\n"
            "; nr  type  resnr  residue  atom  cgnr  charge  mass\n"
            "   1    NA      1       NA    NA     1     1.0  22.990\n"
        )
        species = Species(name="NAT", paths=[topology])

        assert species.charge == 1.0

    def test_unmatched_name_among_several_raises(self, tmp_path: Path):
        """With several molecule types and none named like the species, no charge is picked.

        Either ion could be meant, so the first one in the file is not taken as a guess.
        """
        topology = tmp_path / "ions.itp"
        topology.write_text(
            "[ moleculetype ]\n"
            "NA      1\n"
            "\n"
            "[ atoms ]\n"
            "; nr  type  resnr  residue  atom  cgnr  charge  mass\n"
            "   1    NA      1       NA    NA     1     1.0  22.990\n"
            "\n"
            "[ moleculetype ]\n"
            "CL      1\n"
            "\n"
            "[ atoms ]\n"
            "   1    CL      1       CL    CL     1    -1.0  35.450\n"
        )
        species = Species(name="NAT", paths=[topology])

        with pytest.raises(ValueError, match="Can't tell the charge of NAT"):
            species.charge

    def test_without_atoms_raises(self, tmp_path: Path):
        """A topology file that describes no molecule gives no charge, not a zero.

        A force field file is like this: its atom types carry charges, but no molecule
        type has atoms.
        """
        topology = tmp_path / "forcefield.itp"
        topology.write_text(
            "[ defaults ]\n"
            "; nbfunc  comb-rule  gen-pairs  fudgeLJ  fudgeQQ\n"
            "       1          2        yes      1.0      1.0\n"
            "\n"
            "[ atomtypes ]\n"
            "; name  at.num     mass  charge  ptype  sigma  epsilon\n"
            "    OT       8  15.9994  -0.834      A  0.315    0.636\n"
        )
        species = Species(name="MOL", paths=[topology])

        with pytest.raises(ValueError, match="Can't tell the charge of MOL"):
            species.charge

    def test_conditional_block_read_as_undefined(self, tmp_path: Path):
        """Of the two branches of an #ifdef block, only the #else one is counted.

        That is how gmx grompp reads the file when the run defines nothing. The second
        atom is written once per branch, as the heavy-hydrogen variants in GROMACS's own
        topologies are.
        """
        topology = tmp_path / "MOL.itp"
        topology.write_text(
            "[ moleculetype ]\n"
            "MOL     3\n"
            "\n"
            "[ atoms ]\n"
            "; nr  type  resnr  residue  atom  cgnr  charge  mass\n"
            "   1     P      1      MOL    P1     1   1.700  30.974\n"
            "#ifdef HEAVY_H\n"
            "   2    OA      1      MOL    O1     1  -0.500  12.975\n"
            "#else\n"
            "   2    OA      1      MOL    O1     1  -0.700  15.999\n"
            "#endif\n"
            "   3    OM      1      MOL    O2     1  -2.000  15.999\n"
        )
        species = Species(name="MOL", paths=[topology])

        assert species.charge == -1.0


class TestSpeciesMasses:
    """Tests for Species.masses."""

    def test_reads_mass_column_in_order(self, tmp_path: Path):
        """The masses are the mass column of the atoms section, one per atom, in order."""
        topology = tmp_path / "MOL.itp"
        topology.write_text(
            "[ moleculetype ]\n"
            "MOL     3\n"
            "\n"
            "[ atoms ]\n"
            "; nr  type  resnr  residue  atom  cgnr  charge  mass\n"
            "   1    SL      1      MOL    S1     1   1.330  32.060   ; qtot  1.330\n"
            "   2   O2L      1      MOL    O1     2  -0.650  15.999   ; qtot  0.680\n"
            "   3    HL      1      MOL    H1     3  -1.680   1.008   ; qtot -1.000\n"
        )
        species = Species(name="MOL", paths=[topology])

        assert species.masses == (32.060, 15.999, 1.008)

    def test_without_topology_is_none(self, tmp_path: Path):
        """A species holding only a structure file has no topology to read masses from."""
        structure = tmp_path / "MOL.gro"
        structure.write_text("placeholder")
        species = Species(name="MOL", paths=[structure])

        assert species.masses is None

    def test_missing_mass_column_is_none(self, tmp_path: Path):
        """An atom without a mass column takes its mass from the force field, not read here.

        The charge is still known, so only the masses are given up.
        """
        topology = tmp_path / "MOL.itp"
        topology.write_text(
            "[ moleculetype ]\n"
            "MOL     3\n"
            "\n"
            "[ atoms ]\n"
            "; nr  type  resnr  residue  atom  cgnr  charge  mass\n"
            "   1    SL      1      MOL    S1     1   1.330  32.060\n"
            "   2   O2L      1      MOL    O1     2  -1.330\n"
        )
        species = Species(name="MOL", paths=[topology])

        assert species.masses is None
        assert species.charge == 0.0

    def test_conditional_block_read_as_undefined(self, tmp_path: Path):
        """Of the two branches of an #ifdef block, only the #else one gives masses.

        Heavy-hydrogen topologies keep their repartitioned masses in such a block.
        """
        topology = tmp_path / "MOL.itp"
        topology.write_text(
            "[ moleculetype ]\n"
            "MOL     3\n"
            "\n"
            "[ atoms ]\n"
            "; nr  type  resnr  residue  atom  cgnr  charge  mass\n"
            "   1     C      1      MOL    C1     1  -0.300  12.011\n"
            "#ifdef HEAVY_H\n"
            "   2     H      1      MOL    H1     1   0.300   3.024\n"
            "#else\n"
            "   2     H      1      MOL    H1     1   0.300   1.008\n"
            "#endif\n"
        )
        species = Species(name="MOL", paths=[topology])

        assert species.masses == (12.011, 1.008)

    def test_reads_molecule_named_like_species(self, tmp_path: Path):
        """Of several molecule types in one file, the one named like the species is read."""
        topology = tmp_path / "ions.itp"
        topology.write_text(
            "[ moleculetype ]\n"
            "CL      1\n"
            "\n"
            "[ atoms ]\n"
            "   1    CL      1       CL    CL     1    -1.0  35.450\n"
            "\n"
            "[ moleculetype ]\n"
            "CA      1\n"
            "\n"
            "[ atoms ]\n"
            "   1    CA      1       CA    CA     1     2.0  40.080\n"
        )
        species = Species(name="CA", paths=[topology])

        assert species.masses == (40.080,)

    def test_unmatched_name_among_several_raises(self, tmp_path: Path):
        """With several molecule types and none named like the species, none is picked."""
        topology = tmp_path / "ions.itp"
        topology.write_text(
            "[ moleculetype ]\n"
            "NA      1\n"
            "\n"
            "[ atoms ]\n"
            "   1    NA      1       NA    NA     1     1.0  22.990\n"
            "\n"
            "[ moleculetype ]\n"
            "CL      1\n"
            "\n"
            "[ atoms ]\n"
            "   1    CL      1       CL    CL     1    -1.0  35.450\n"
        )
        species = Species(name="NAT", paths=[topology])

        with pytest.raises(ValueError, match="Can't tell the masses of NAT"):
            species.masses


class TestComponent:
    def test_serialization_roundtrip(self):
        obj = Component(name="TestComponent")
        ser = obj.to_dict()
        restored = Component.from_dict(ser)

        # Component._attr_param_map: name, mint, mext, counter_ion
        # (scalars; counter_ion is None by default), paths (empty collection).
        assert restored.name == obj.name
        assert restored.mint == obj.mint
        assert restored.mext == obj.mext
        assert restored.counter_ion == obj.counter_ion
        assert len(restored.paths) == len(obj.paths)


class _ShellComponent(Component):
    """A Component that sees itself running in the IPython shell it is given."""

    def __init__(self, *, shell: str | None, **kwargs: Any) -> None:
        super().__init__(**kwargs)
        self._shell = shell

    def _ipython_shell(self) -> str | None:
        return self._shell


class TestComponentShow:
    """Tests for Component.show.

    pytest runs outside IPython, so other shells are simulated by _ShellComponent,
    which overrides only the shell lookup with the shell it is given.
    """

    def test_without_structure_file_shows_nothing(self, tmp_path: Path):
        """A component holding no structure file has nothing to render, even in a notebook.

        Only a topology file is held. The notebook shell rules out the other way show
        returns None, running outside IPython.
        """
        topology = tmp_path / "TestComponent.itp"
        topology.write_text("placeholder")
        component = _ShellComponent(
            shell="ZMQInteractiveShell", name="TestComponent", paths=[topology]
        )

        assert component.show() is None

    def test_outside_ipython_shows_nothing(self, tmp_path: Path):
        """Outside IPython there is no notebook to render into, even with a structure file.

        pytest itself runs outside IPython, so the plain Component's own shell lookup
        finds none.
        """
        structure = tmp_path / "TestComponent.gro"
        structure.write_text("placeholder")
        component = Component(name="TestComponent", paths=[structure])

        assert component.show() is None

    def test_in_terminal_ipython_raises(self, tmp_path: Path):
        """Only a Jupyter kernel can render the widget; another IPython shell is refused."""
        structure = tmp_path / "TestComponent.gro"
        structure.write_text("placeholder")
        component = _ShellComponent(
            shell="TerminalInteractiveShell", name="TestComponent", paths=[structure]
        )

        with pytest.raises(NotImplementedError):
            component.show()

    def test_in_notebook_returns_widget(self, tmp_path: Path):
        """In a Jupyter kernel the structure file is handed to an NGLView widget.

        The widget is only built here; rendering happens in the notebook front-end,
        which no test reaches.
        """
        structure = tmp_path / "TestComponent.gro"
        structure.write_text("placeholder")
        component = _ShellComponent(
            shell="ZMQInteractiveShell", name="TestComponent", paths=[structure]
        )

        assert isinstance(component.show(), nglview.NGLWidget)


class TestComponentNumberOfAtoms:
    """Tests for Component.number_of_atoms."""

    def test_without_structure_file_is_none(self, tmp_path: Path):
        """A component holding only a topology file has no structure to count atoms in."""
        topology = tmp_path / "CTA.itp"
        topology.write_text("placeholder")
        component = Component(name="CTA", paths=[topology])

        assert component.number_of_atoms is None

    def test_gro_counts_one_molecule(self, tmp_path: Path):
        """Of several molecules of the component in the file, only one is counted."""
        structure = tmp_path / "CTA.gro"
        structure.write_text(
            "two CTA molecules\n"
            "    6\n"
            "    1CTA     N1    1   0.000   0.000   0.000\n"
            "    1CTA     C1    2   0.100   0.000   0.000\n"
            "    1CTA     C2    3   0.200   0.000   0.000\n"
            "    2CTA     N1    4   0.000   0.500   0.000\n"
            "    2CTA     C1    5   0.100   0.500   0.000\n"
            "    2CTA     C2    6   0.200   0.500   0.000\n"
            "   1.00000   1.00000   1.00000\n"
        )
        component = Component(name="CTA", paths=[structure])

        assert component.number_of_atoms == 3

    def test_gro_skips_other_residues(self, tmp_path: Path):
        """Atoms of residues named otherwise than the component are left out of the count.

        The library's CTA.gro is laid out like this, with an SDS molecule before the CTA one.
        """
        structure = tmp_path / "CTA.gro"
        structure.write_text(
            "SDS then CTA\n"
            "    5\n"
            "    1SDS     S1    1   0.000   0.000   0.000\n"
            "    1SDS     S2    2   0.100   0.000   0.000\n"
            "    2CTA     N1    3   0.000   0.500   0.000\n"
            "    2CTA     C1    4   0.100   0.500   0.000\n"
            "    2CTA     C2    5   0.200   0.500   0.000\n"
            "   1.00000   1.00000   1.00000\n"
        )
        component = Component(name="CTA", paths=[structure])

        assert component.number_of_atoms == 3

    def test_pdb_counts_atoms(self, tmp_path: Path):
        """A PDB structure file is counted like a GRO one."""
        structure = tmp_path / "CTA.pdb"
        structure.write_text(
            "REMARK    one CTA molecule\n"
            "ATOM      1  N1  CTA     1       0.000   0.000   0.000  1.00  0.00\n"
            "ATOM      2  C1  CTA     1       1.000   0.000   0.000  1.00  0.00\n"
            "ATOM      3  C2  CTA     1       2.000   0.000   0.000  1.00  0.00\n"
            "END\n"
        )
        component = Component(name="CTA", paths=[structure])

        assert component.number_of_atoms == 3

    def test_config_counts_atoms(self, tmp_path: Path):
        """A DL_POLY CONFIG structure file is counted like a GRO one."""
        structure = tmp_path / "CTA.dlp"
        structure.write_text(
            "one CTA molecule\n"
            "         0         0         3\n"
            "N1         1\n"
            "      0.000000      0.000000      0.000000\n"
            "C1         2\n"
            "      1.000000      0.000000      0.000000\n"
            "C2         3\n"
            "      2.000000      0.000000      0.000000\n"
        )
        component = Component(name="CTA", paths=[structure])

        assert component.number_of_atoms == 3


class TestComponentBoneLength:
    """Tests for Component.bone_length."""

    def test_unset_bone_runs_from_the_last_atom_to_the_first(self, tmp_path: Path):
        """With mint and mext left at 0/0 the bone is (last atom, first atom)."""
        structure = tmp_path / "CTA.gro"
        structure.write_text(
            "one CTA molecule\n"
            "    3\n"
            "    1CTA     N1    1   0.000   0.000   0.000\n"
            "    1CTA     C1    2   0.100   0.000   0.000\n"
            "    1CTA     C2    3   0.200   0.000   0.000\n"
            "   1.00000   1.00000   1.00000\n"
        )
        component = Component(name="CTA", paths=[structure])

        assert component.bone == (2, 0)
        assert component.bone_length == pytest.approx(0.2)

    def test_unset_bone_without_structure_file_is_none(self):
        """An unset bone needs a structure file to count the atoms in."""
        component = Component(name="CTA")

        assert component.bone is None
        assert component.bone_length is None

    def test_without_structure_file_is_none(self, tmp_path: Path):
        """A set bone needs a structure file to be measured on."""
        topology = tmp_path / "CTA.itp"
        topology.write_text("placeholder")
        component = Component(name="CTA", paths=[topology], mint=2, mext=0)

        assert component.bone_length is None

    def test_gro_distance(self, tmp_path: Path):
        """The bone is the straight distance from mint to mext, in nm as GRO holds it."""
        structure = tmp_path / "CTA.gro"
        structure.write_text(
            "one CTA molecule\n"
            "    3\n"
            "    1CTA     N1    1   0.000   0.000   0.000\n"
            "    1CTA     C1    2   0.100   0.000   0.000\n"
            "    1CTA     C2    3   0.300   0.400   0.000\n"
            "   1.00000   1.00000   1.00000\n"
        )
        component = Component(name="CTA", paths=[structure], mint=2, mext=0)

        assert component.bone_length == pytest.approx(0.5)

    def test_pdb_distance_in_nm(self, tmp_path: Path):
        """PDB coordinates are in Å; the bone comes out in nm."""
        structure = tmp_path / "CTA.pdb"
        structure.write_text(
            "REMARK    one CTA molecule\n"
            "ATOM      1  N1  CTA     1       0.000   0.000   0.000  1.00  0.00\n"
            "ATOM      2  C1  CTA     1       1.000   0.000   0.000  1.00  0.00\n"
            "ATOM      3  C2  CTA     1       3.000   4.000   0.000  1.00  0.00\n"
            "END\n"
        )
        component = Component(name="CTA", paths=[structure], mint=2, mext=0)

        assert component.bone_length == pytest.approx(0.5)

    def test_reversed_bone_same_length(self, tmp_path: Path):
        """With mint and mext the other way round, the length is the same."""
        structure = tmp_path / "CTA.gro"
        structure.write_text(
            "one CTA molecule\n"
            "    3\n"
            "    1CTA     N1    1   0.000   0.000   0.000\n"
            "    1CTA     C1    2   0.100   0.000   0.000\n"
            "    1CTA     C2    3   0.300   0.400   0.000\n"
            "   1.00000   1.00000   1.00000\n"
        )
        component = Component(name="CTA", paths=[structure], mint=0, mext=2)

        assert component.bone_length == pytest.approx(0.5)


class TestComponentMoleculeLength:
    """Tests for Component.molecule_length."""

    def test_first_to_last_atom_whatever_the_bone(self, tmp_path: Path):
        """The bone covers atoms 0 to 1 only; the length still spans the molecule."""
        structure = tmp_path / "CTA.gro"
        structure.write_text(
            "one CTA molecule\n"
            "    3\n"
            "    1CTA     N1    1   0.000   0.000   0.000\n"
            "    1CTA     C1    2   0.100   0.000   0.000\n"
            "    1CTA     C2    3   0.300   0.400   0.000\n"
            "   1.00000   1.00000   1.00000\n"
        )
        component = Component(name="CTA", paths=[structure], mint=1, mext=0)

        assert component.bone_length == pytest.approx(0.1)
        assert component.molecule_length == pytest.approx(0.5)

    def test_without_structure_file_is_none(self):
        assert Component(name="CTA").molecule_length is None

    def test_one_atom_is_none(self, tmp_path: Path):
        structure = tmp_path / "CTA.gro"
        structure.write_text(
            "one CTA atom\n"
            "    1\n"
            "    1CTA     N1    1   0.000   0.000   0.000\n"
            "   1.00000   1.00000   1.00000\n"
        )

        assert Component(name="CTA", paths=[structure]).molecule_length is None


class TestComponentFromSmiles:
    """Tests for Component.from_smiles."""

    SDS = "CCCCCCCCCCCCOS(=O)(=O)[O-]"

    def test_gro_structure(self):
        """SDS written tail first is one 42-atom molecule, its bone from tail end to head."""
        component = Component.from_smiles("SDS", self.SDS, (3.0, 3.0, 3.0))

        assert component.structure_file_path.name == "SDS.gro"
        assert component.number_of_atoms == 42
        assert (component.mint, component.mext) == (0, 41)

    def test_gro_box_and_title(self):
        """The .gro file holds the given box in nm, and its title starts with the formula."""
        component = Component.from_smiles("SDS", self.SDS, (3.0, 4.0, 5.0), formula="C12H25SO4")

        lines = component.structure_file_path.read_text().splitlines()
        assert lines[0].startswith("C12H25SO4")
        assert [float(length) for length in lines[-1].split()] == [3.0, 4.0, 5.0]

    def test_pdb_structure(self):
        """As .pdb, the molecule is written in Å and reads back as the .gro one does."""
        gro = Component.from_smiles("SDS", self.SDS, (3.0, 3.0, 3.0))
        pdb = Component.from_smiles("SDS", self.SDS, (3.0, 3.0, 3.0), extension=".pdb")

        assert pdb.structure_file_path.name == "SDS.pdb"
        assert pdb.number_of_atoms == 42
        assert pdb.bone_length == pytest.approx(gro.bone_length, abs=1e-3)

    @pytest.mark.parametrize("component_class", [Component, Lipid, Surfactant])
    def test_returns_calling_class(self, component_class: type[Component]):
        """It returns an instance of the class it's called on, as load does."""
        component = component_class.from_smiles("SDS", self.SDS, (3.0, 3.0, 3.0))

        assert type(component) is component_class

    def test_unknown_extension_raises(self):
        """Only .gro and .pdb can be written."""
        with pytest.raises(ValueError):
            Component.from_smiles("SDS", self.SDS, (3.0, 3.0, 3.0), extension=".xyz")

    def test_name_longer_than_residue_name_raises(self):
        """A name over 5 characters can't be the residue name the file is read back by."""
        with pytest.raises(ValueError):
            Component.from_smiles("SDSLON", self.SDS, (3.0, 3.0, 3.0))

    @pytest.mark.parametrize(
        "smiles",
        [
            "CC)C",  # ')' without '(', refused by the SMILES parser
            "[Na+]",  # a single atom, which the generator can't place
            "Xx",  # an unknown element
        ],
    )
    def test_unbuildable_smiles_raises(self, smiles: str):
        """Whatever the generator fails on comes out as ValueError."""
        with pytest.raises(ValueError):
            Component.from_smiles("MOL", smiles, (3.0, 3.0, 3.0))

    @pytest.mark.filterwarnings("ignore:invalid value encountered in divide:RuntimeWarning")
    def test_nan_coordinates_raise(self):
        """A lipid name the generator realigns tails for, on another molecule, gives NaN.

        POPC2 is on the generator's list of lipids whose tails it realigns when not aligning
        to Z; on SDS that divides by zero and leaves most atoms at NaN.
        """
        with pytest.raises(ValueError):
            Component.from_smiles("POPC2", self.SDS, (3.0, 3.0, 3.0))


class TestComponents:
    def test_serialization_roundtrip(self):
        obj = Components(name="TestComponents")
        ser = obj.to_dict()
        restored = Components.from_dict(ser)

        # name, length_limit -> scalars; _items -> empty collection (compare length).
        assert restored.name == obj.name
        assert restored.length_limit == obj.length_limit
        assert len(restored.names) == len(obj.names)


class TestBufferComponent:
    def test_formula_units(self):
        """0.15 mol/L in a 1000 nm³ box holds 90 formula units.

        One mol/L is 0.602214076 particles per nm³, so the exact figure is 90.33.
        """
        assert BufferComponent.formula_units(0.15, 1000.0) == 90

    def test_formula_units_zero_concentration(self):
        """At a zero concentration nothing is dissolved, whatever the box."""
        assert BufferComponent.formula_units(0.0, 1000.0) == 0

    def test_negative_concentration_raises(self):
        """A concentration below zero is refused, and the held one stays."""
        component = BufferComponent(name="TestBufferComponent", concentration=0.1)

        with pytest.raises(ValueError, match="can't be negative"):
            component.concentration = -0.1
        assert component.concentration == 0.1


class TestSalt:
    @staticmethod
    def _ion(tmp_path: Path, name: str, charge: float) -> Ion:
        """An ion whose one-atom topology file gives it the charge."""
        topology = tmp_path / f"{name}.itp"
        topology.write_text(
            "[ moleculetype ]\n"
            f"{name}  1\n"
            "\n"
            "[ atoms ]\n"
            "; nr  type  resnr  residue  atom  cgnr  charge  mass\n"
            f"   1  {name}  1  {name}  {name}  1  {charge}  1.0\n"
        )
        return Ion(name=name, paths=[topology])

    def test_serialization_roundtrip(self):
        # Faux ions holding no files are injected, so the roundtrip stays offline and
        # their charge is not read.
        obj = Salt(
            name="TestSalt",
            cation=Ion(name="FauxCation"),
            cation_count=1,
            anion=Ion(name="FauxAnion"),
            anion_count=2,
            concentration=0.1,
        )
        ser = obj.to_dict()
        restored = Salt.from_dict(ser)

        # Salt._attr_param_map: name, concentration, cation_count, anion_count (scalars);
        # paths (empty collection); cation, anion (BaseItems, compared by name).
        assert restored.name == obj.name
        assert restored.concentration == obj.concentration
        assert restored.cation_count == obj.cation_count
        assert restored.anion_count == obj.anion_count
        assert len(restored.paths) == len(obj.paths)
        assert restored.cation.name == obj.cation.name
        assert restored.anion.name == obj.anion.name

    def test_cation_with_negative_charge_raises(self, tmp_path: Path):
        """An ion whose topology gives it a negative charge is refused as the cation."""
        salt = Salt(name="TestSalt")
        chloride = self._ion(tmp_path, "CLA", -1.0)

        with pytest.raises(ValueError, match="cation must be positively charged"):
            salt.cation = chloride
        assert salt.cation is None

    def test_anion_with_positive_charge_raises(self, tmp_path: Path):
        """An ion whose topology gives it a positive charge is refused as the anion."""
        salt = Salt(name="TestSalt")
        sodium = self._ion(tmp_path, "NAT", 1.0)

        with pytest.raises(ValueError, match="anion must be negatively charged"):
            salt.anion = sodium
        assert salt.anion is None

    def test_ion_without_topology_is_accepted(self):
        """An ion holding no topology file has no known charge, so it fits either place."""
        cation = Ion(name="FauxCation")
        anion = Ion(name="FauxAnion")

        salt = Salt(name="TestSalt", cation=cation, anion=anion)

        assert salt.cation is cation
        assert salt.anion is anion

    def test_count_below_one_raises(self):
        """A formula unit holds at least one of each ion; zero is refused for both."""
        salt = Salt(name="TestSalt", cation_count=1, anion_count=2)

        with pytest.raises(ValueError, match="at least one cation"):
            salt.cation_count = 0
        with pytest.raises(ValueError, match="at least one anion"):
            salt.anion_count = 0
        assert salt.cation_count == 1
        assert salt.anion_count == 2

    def test_charge_neutral(self, tmp_path: Path):
        """One calcium (+2) and two chlorides (-1 each) make a neutral formula unit."""
        salt = Salt(
            name="CaCl2",
            cation=self._ion(tmp_path, "CAL", 2.0),
            anion=self._ion(tmp_path, "CLA", -1.0),
            anion_count=2,
        )

        assert salt.charge == 0.0

    def test_charge_none_without_anion(self, tmp_path: Path):
        """With an ion missing there is no formula unit to take the charge of."""
        salt = Salt(name="TestSalt", cation=self._ion(tmp_path, "NAT", 1.0))

        assert salt.charge is None


class TestBufferComponents:
    def test_serialization_roundtrip(self):
        obj = BufferComponents(name="TestBufferComponents")
        ser = obj.to_dict()
        restored = BufferComponents.from_dict(ser)

        # name, length_limit -> scalars; _items -> empty collection (compare length).
        assert restored.name == obj.name
        assert restored.length_limit == obj.length_limit
        assert len(restored.names) == len(obj.names)

    def test_unique_names_enforced(self):
        """A second buffer component under a held name is refused."""
        components = BufferComponents(name="TestBufferComponents")
        components.append(Salt(name="NaCl"))

        with pytest.raises(ValueError, match="requires unique names"):
            components.append(Salt(name="NaCl"))
        assert components.names == ("NaCl",)


class TestBuffer:
    def test_serialization_roundtrip(self):
        # A faux solvent is injected, so the roundtrip covers a solvent without the library.
        obj = Buffer(name="TestBuffer", solvent=Solvent(name="FauxSolvent"))
        ser = obj.to_dict()
        restored = Buffer.from_dict(ser)

        # Buffer._attr_param_map: name (scalar); paths (empty collection);
        # solvent (BaseItem, compared by name); components (empty collection).
        assert restored.name == obj.name
        assert len(restored.paths) == len(obj.paths)
        assert restored.solvent.name == obj.solvent.name
        assert len(restored.components.names) == len(obj.components.names)

    def test_serialization_roundtrip_without_solvent(self):
        obj = Buffer(name="TestBuffer")
        ser = obj.to_dict()
        restored = Buffer.from_dict(ser)

        # Buffer._attr_param_map: name (scalar); paths (empty collection);
        # solvent (None); components (empty collection).
        assert restored.name == obj.name
        assert len(restored.paths) == len(obj.paths)
        assert restored.solvent is None
        assert len(restored.components.names) == len(obj.components.names)

    def test_wrong_components_type_raises(self):
        """A plain list of salts is refused; the components come as a BufferComponents."""
        with pytest.raises(TypeCheckError):
            Buffer(
                name="TestBuffer",
                solvent=Solvent(name="FauxSolvent"),
                components=[Salt(name="NaCl")],
            )
