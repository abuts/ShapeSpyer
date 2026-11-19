from pathlib import Path

import pytest

from shapes.project.files import AppFileManager
from shapes.project.species import Buffer, Component, Ion, Salt, Solvent
from shapes.project.sample_model import SampleModel
from shapes.project.structure import BallStructure, LatticeStructure, RingStructure

COMPONENTS = Path(__file__).parents[3] / "assets" / "components"
SDS_GRO = COMPONENTS / "surfactants" / "SDS" / "SDS.gro"


class TestSampleModel:
    def test_serialization_roundtrip(self):
        # A faux buffer, holding a faux solvent, and a faux structure are injected so
        # every nested BaseItem dependency is controlled and the roundtrip stays offline
        # (SampleModel loads a real solvent by default).
        obj = SampleModel(
            name="TestSampleModel",
            buffer=Buffer(name="FauxBuffer", solvent=Solvent(name="FauxSolvent")),
            structure=RingStructure(name="FauxStructure"),
        )
        ser = obj.to_dict()
        restored = SampleModel.from_dict(ser)

        # SampleModel._attr_param_map serializes:
        #   name -> scalar
        #   paths -> empty collection (compare length)
        #   buffer, structure -> BaseItems (compare their scalar attrs)
        assert restored.name == obj.name
        assert len(restored.paths) == len(obj.paths)
        assert restored.buffer.name == obj.buffer.name
        assert restored.structure.name == obj.structure.name


class TestSampleModelCheckCharges:
    """Tests for SampleModel.check_charges."""

    @staticmethod
    def _topology(tmp_path: Path, name: str, charge: float) -> Path:
        """A one-atom topology file giving the molecule *name* the charge."""
        topology = tmp_path / f"{name}.itp"
        topology.write_text(
            "[ moleculetype ]\n"
            f"{name}  1\n"
            "\n"
            "[ atoms ]\n"
            "; nr  type  resnr  residue  atom  cgnr  charge  mass\n"
            f"   1  {name}  1  {name}  {name}  1  {charge}  1.0\n"
        )
        return topology

    def _ion(self, tmp_path: Path, name: str, charge: float) -> Ion:
        """An ion whose topology gives it the charge."""
        return Ion(name=name, paths=[self._topology(tmp_path, name, charge)])

    def _component(
        self, tmp_path: Path, name: str, charge: float, counter_ion: Ion | None = None
    ) -> Component:
        """A component whose topology gives it the charge."""
        return Component(
            name=name, paths=[self._topology(tmp_path, name, charge)], counter_ion=counter_ion
        )

    @staticmethod
    def _model(components: list[Component], salts: tuple[Salt, ...] = ()) -> SampleModel:
        """A sample model of a ball of the components, in a buffer of the salts.

        The buffer holds a faux solvent, so the model is built offline.
        """
        structure = BallStructure(name="TestBall")
        for component in components:
            structure.components.append(component)
        buffer = Buffer(name="TestBuffer", solvent=Solvent(name="FauxSolvent"))
        for salt in salts:
            buffer.components.append(salt)
        return SampleModel(name="TestSampleModel", structure=structure, buffer=buffer)

    def test_balanced_model_passes(self, tmp_path: Path):
        """Each charged component has an ion of the opposite sign, and the salt is neutral.

        The neutral component needs no counter ion. Nothing is raised.
        """
        sodium = self._ion(tmp_path, "NAT", 1.0)
        chloride = self._ion(tmp_path, "CLA", -1.0)
        model = self._model(
            [
                self._component(tmp_path, "SDS", -1.0, counter_ion=sodium),
                self._component(tmp_path, "DOPC", 0.0),
            ],
            (Salt(name="NaCl", cation=sodium, anion=chloride, concentration=0.15),),
        )

        model.check_charges()

    def test_charged_component_without_counter_ion_raises(self, tmp_path: Path):
        """A charged component left without a counter ion is named with its charge."""
        model = self._model([self._component(tmp_path, "SDS", -1.0)])

        with pytest.raises(ValueError, match=r"SDS \(-1\) has no counter ion"):
            model.check_charges()

    def test_same_sign_counter_ion_raises(self, tmp_path: Path):
        """A counter ion charged like its component is named together with it."""
        sodium = self._ion(tmp_path, "NAT", 1.0)
        model = self._model([self._component(tmp_path, "CTA", 1.0, counter_ion=sodium)])

        with pytest.raises(ValueError, match=r"NAT \(\+1\) can't neutralise CTA \(\+1\)"):
            model.check_charges()

    def test_counter_ion_needed_in_fractions_raises(self, tmp_path: Path):
        """A +2 ion would need half an ion per SDS, which an odd count can't balance."""
        calcium = self._ion(tmp_path, "CAL", 2.0)
        model = self._model([self._component(tmp_path, "SDS", -1.0, counter_ion=calcium)])

        with pytest.raises(
            ValueError, match=r"SDS \(-1\) can't be neutralised reliably with CAL \(\+2\)"
        ):
            model.check_charges()

    def test_component_without_topology_raises(self, tmp_path: Path):
        """A component holding only a structure file has no charge to check.

        The library's CTA is like this, with a .gro and no .itp.
        """
        structure = tmp_path / "CTA.gro"
        structure.write_text("placeholder")
        model = self._model([Component(name="CTA", paths=[structure])])

        with pytest.raises(ValueError, match="CTA has no topology file"):
            model.check_charges()

    def test_unreadable_topology_raises(self, tmp_path: Path):
        """A topology the charge can't be read from is reported, not raised on the spot.

        The file only includes another one, which is not followed.
        """
        topology = tmp_path / "SDS.itp"
        topology.write_text('#include "elsewhere.itp"\n')
        model = self._model([Component(name="SDS", paths=[topology])])

        with pytest.raises(ValueError, match="Can't tell the charge of SDS"):
            model.check_charges()

    def test_charged_salt_raises(self, tmp_path: Path):
        """One calcium (+2) with one chloride (-1) leaves +1 on each formula unit."""
        salt = Salt(
            name="CaCl",
            cation=self._ion(tmp_path, "CAL", 2.0),
            anion=self._ion(tmp_path, "CLA", -1.0),
        )
        model = self._model([], (salt,))

        with pytest.raises(ValueError, match=r"Salt CaCl carries \+1 per formula unit"):
            model.check_charges()

    def test_incomplete_salt_raises(self, tmp_path: Path):
        """A salt with its anion missing is named as incomplete."""
        salt = Salt(name="NaCl", cation=self._ion(tmp_path, "NAT", 1.0))
        model = self._model([], (salt,))

        with pytest.raises(ValueError, match="Salt NaCl lacks an ion"):
            model.check_charges()

    def test_all_problems_in_one_error(self, tmp_path: Path):
        """Every component and salt is gone over first, so one error names them all."""
        sodium = self._ion(tmp_path, "NAT", 1.0)
        salt = Salt(
            name="CaCl",
            cation=self._ion(tmp_path, "CAL", 2.0),
            anion=self._ion(tmp_path, "CLA", -1.0),
        )
        model = self._model(
            [
                self._component(tmp_path, "SDS", -1.0),
                self._component(tmp_path, "CTA", 1.0, counter_ion=sodium),
            ],
            (salt,),
        )

        with pytest.raises(ValueError) as excinfo:
            model.check_charges()
        message = str(excinfo.value)
        assert "SDS (-1) has no counter ion" in message
        assert "NAT (+1) can't neutralise CTA (+1)" in message
        assert "Salt CaCl carries +1 per formula unit" in message

    def test_lattice_motif_components_checked(self, tmp_path: Path):
        """In a lattice, the components of its motif are the ones checked."""
        motif = BallStructure(name="TestBall")
        motif.components.append(self._component(tmp_path, "SDS", -1.0))
        model = SampleModel(
            name="TestSampleModel",
            structure=LatticeStructure(name="TestLattice", motif=motif),
            buffer=Buffer(name="TestBuffer", solvent=Solvent(name="FauxSolvent")),
        )

        with pytest.raises(ValueError, match=r"SDS \(-1\) has no counter ion"):
            model.check_charges()


class TestSampleModelTopologyFiles:
    """Tests for SampleModel.topology_files."""

    @staticmethod
    def _itp(directory: Path, name: str, text: str = "same") -> Path:
        """A topology file of the name, holding the text."""
        directory.mkdir(parents=True, exist_ok=True)
        path = directory / f"{name}.itp"
        path.write_text(text)
        return path

    def test_identical_copy_listed_once_in_order(self, tmp_path: Path):
        """The salt's NAT, an identical copy of the counter ion's file, is listed once.

        The files follow the components, their counter ions, the salts' ions and the
        solvent.
        """
        library, project = tmp_path.resolve() / "library", tmp_path.resolve() / "project"
        structure = BallStructure(name="TestBall")
        structure.components.append(
            Component(
                name="SDS",
                paths=[self._itp(library, "SDS")],
                counter_ion=Ion(name="NAT", paths=[self._itp(library, "NAT")]),
            )
        )
        buffer = Buffer(
            name="TestBuffer", solvent=Solvent(name="TIP3", paths=[self._itp(library, "TIP3")])
        )
        buffer.components.append(
            Salt(
                name="NaCl",
                cation=Ion(name="NAT", paths=[self._itp(project, "NAT")]),
                anion=Ion(name="CLA", paths=[self._itp(library, "CLA")]),
                concentration=0.15,
            )
        )
        model = SampleModel(name="TestSampleModel", structure=structure, buffer=buffer)

        assert model.topology_files() == (
            library / "SDS.itp",
            library / "NAT.itp",
            library / "CLA.itp",
            library / "TIP3.itp",
        )

    def test_different_files_under_one_name_raise(self, tmp_path: Path):
        """A user's own NAT.itp beside the library's would overwrite it in toppar/."""
        library, user = tmp_path.resolve() / "library", tmp_path.resolve() / "user"
        structure = BallStructure(name="TestBall")
        structure.components.append(
            Component(
                name="SDS",
                paths=[self._itp(library, "SDS")],
                counter_ion=Ion(name="NAT", paths=[self._itp(library, "NAT")]),
            )
        )
        buffer = Buffer(name="TestBuffer")
        buffer.components.append(
            Salt(
                name="NaCl",
                cation=Ion(name="NAT", paths=[self._itp(user, "NAT", "other charges")]),
                anion=Ion(name="CLA", paths=[self._itp(library, "CLA")]),
                concentration=0.15,
            )
        )
        model = SampleModel(name="TestSampleModel", structure=structure, buffer=buffer)

        with pytest.raises(ValueError, match="Different topology files share a name") as excinfo:
            model.topology_files()

        assert str(user / "NAT.itp") in str(excinfo.value)


class TestSampleModelIonBatches:
    """Tests for SampleModel.ion_batches."""

    def test_batches_of_one_ion_follow_each_other(self):
        """The salt's chloride follows the counter ions' chloride, before the sodium.

        Each batch keeps its own count: 168 CTA need 168 CLA, and NaCl at 0.15 mol/L in
        1000 nm³ makes 90 formula units.
        """
        batches = SampleModel.ion_batches(
            counter_ions=[("CTA", "CLA", 1)],
            salts=[("NAT", 1, "CLA", 1, 0.15)],
            molecules=[("CTA", 168)],
            volume_nm3=1000.0,
        )

        assert batches == [("CLA", 168), ("CLA", 90), ("NAT", 90)]

    def test_neutral_component_gets_no_batch(self):
        """A neutral DOPC may keep a counter ion, but none of it is inserted."""
        batches = SampleModel.ion_batches(
            counter_ions=[("DOPC", "NAT", 0)],
            salts=[],
            molecules=[("DOPC", 50)],
            volume_nm3=1000.0,
        )

        assert batches == []


@pytest.mark.usefixtures("fresh_file_manager")
class TestSampleModelAssemble:
    """Tests for SampleModel.assemble with nothing to add, so without gmx.

    The structure is a ring of the single SDS molecule shipped in assets.
    """

    @staticmethod
    def _ring() -> RingStructure:
        """An SDS ring, never assembled."""
        ring = RingStructure(name="SDSRing")
        ring.components.append(Component(name="SDS", paths=[SDS_GRO]))
        return ring

    def test_model_holds_its_gro_and_the_structure_none(self):
        """The generator writes the model's own .gro, and the structure holds no file.

        Nothing is added, so there is no .top. The log lies beside the .gro.
        """
        ring = self._ring()
        model = SampleModel(name="Model", structure=ring, buffer=Buffer(name="TestBuffer"))

        model.assemble()

        working_dir = AppFileManager().locate_asset_dir(model)
        assert set(model.paths) == {working_dir / "Model.gro", working_dir / "assembly.log"}
        assert ring.paths == ()
        assert sorted(path.name for path in working_dir.iterdir()) == [
            "Model.gro",
            "assembly.log",
        ]

    def test_earlier_top_goes_and_the_structure_keeps_its_gro(self):
        """The model's earlier .top leaves the registry and the disk; the ring's .gro stays.

        The ring was assembled on its own first, and the model held a .top from an
        assembly with ions. A model assembly changes only the model's files.
        """
        ring = self._ring()
        ring.assemble()
        ring_paths = ring.paths
        model = SampleModel(name="Model", structure=ring, buffer=Buffer(name="TestBuffer"))
        earlier_top = AppFileManager().locate_asset_dir(model) / "Model.top"
        earlier_top.write_text("[ system ]")
        model.paths = [earlier_top]

        model.assemble()

        assert ring.paths == ring_paths
        assert all(path.exists() for path in ring_paths)
        assert earlier_top not in model.paths
        assert not earlier_top.exists()

    def test_lattice_and_its_motif_hold_no_gro(self):
        """The motif is generated in the same run, and neither it nor the lattice keeps a .gro.

        The SDS component, not a structure, keeps the file it holds.
        """
        sds = Component(name="SDS", paths=[SDS_GRO])
        ring = RingStructure(name="SDSRing")
        ring.components.append(sds)
        lattice = LatticeStructure(name="SDSLattice", motif=ring)
        model = SampleModel(name="Model", structure=lattice, buffer=Buffer(name="TestBuffer"))

        model.assemble()

        working_dir = AppFileManager().locate_asset_dir(model)
        assert set(model.paths) == {working_dir / "Model.gro", working_dir / "assembly.log"}
        assert lattice.paths == ()
        assert ring.paths == ()
        assert sds.paths == (SDS_GRO.resolve(),)

    def test_charged_component_without_counter_ion_assembles_bare(self):
        """With nothing to add, charges aren't checked, so a bare SDS ring may stay charged.

        A buffer with ions would refuse SDS, which carries -1, without a counter ion.
        """
        sds = Component(name="SDS", paths=[SDS_GRO, SDS_GRO.with_suffix(".itp")])
        ring = RingStructure(name="SDSRing")
        ring.components.append(sds)
        model = SampleModel(name="Model", structure=ring, buffer=Buffer(name="TestBuffer"))
        assert sds.charge == pytest.approx(-1.0)

        model.assemble()

        working_dir = AppFileManager().locate_asset_dir(model)
        assert set(model.paths) == {working_dir / "Model.gro", working_dir / "assembly.log"}


@pytest.mark.usefixtures("fresh_file_manager")
class TestSampleModelAssembleWithoutGmx:
    """Tests for SampleModel.assemble refusing additions when gmx can't be used.

    The conftest points gmx at a missing file. Each refusal gives the reason before
    anything is written into the model's working directory.
    """

    @staticmethod
    def _ion(name: str) -> Ion:
        """An ion shipped in assets, holding its seed and its topology."""
        return Ion(name=name, paths=sorted((COMPONENTS / "ions" / name).iterdir()))

    def test_counter_ion_needs_gmx(self):
        """SDS's sodium counter ions can only be inserted with gmx."""
        sds = Component(
            name="SDS", paths=[SDS_GRO, SDS_GRO.with_suffix(".itp")], counter_ion=self._ion("NAT")
        )
        ring = RingStructure(name="SDSRing")
        ring.components.append(sds)
        model = SampleModel(name="Model", structure=ring, buffer=Buffer(name="TestBuffer"))

        with pytest.raises(ValueError, match="needs GROMACS, which can't be used"):
            model.assemble()

        assert list(AppFileManager().locate_asset_dir(model).iterdir()) == []

    def test_component_without_itp_is_refused_with_a_solvent(self):
        """Water around an SDS ring needs SDS's .itp in the topology, which it lacks.

        Only a solvent is added, so no charges are checked; the refusal comes before
        gmx is looked at.
        """
        ring = RingStructure(name="SDSRing")
        ring.components.append(Component(name="SDS", paths=[SDS_GRO]))
        tip3 = Solvent(name="TIP3", paths=[COMPONENTS / "solvents" / "TIP3" / "TIP3.itp"])
        model = SampleModel(
            name="Model", structure=ring, buffer=Buffer(name="TestBuffer", solvent=tip3)
        )

        with pytest.raises(ValueError, match="hold no .itp file for the topology: SDS$"):
            model.assemble()

        assert list(AppFileManager().locate_asset_dir(model).iterdir()) == []

    def test_ion_without_a_seed_is_refused(self):
        """A sodium holding only its topology has no .gro for gmx to insert.

        The seeds are checked before gmx is looked at.
        """
        nat = Ion(name="NAT", paths=[COMPONENTS / "ions" / "NAT" / "NAT.itp"])
        sds = Component(name="SDS", paths=[SDS_GRO, SDS_GRO.with_suffix(".itp")], counter_ion=nat)
        ring = RingStructure(name="SDSRing")
        ring.components.append(sds)
        model = SampleModel(name="Model", structure=ring, buffer=Buffer(name="TestBuffer"))

        with pytest.raises(ValueError, match="hold no .gro file to insert: NAT$"):
            model.assemble()

        assert list(AppFileManager().locate_asset_dir(model).iterdir()) == []
