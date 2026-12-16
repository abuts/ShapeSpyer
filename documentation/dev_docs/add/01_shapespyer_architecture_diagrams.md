# Shapespyer Architecture, Class & Dependency Diagrams

Portable architecture and UML class reference for `shapes/` and `scripts/` (123 classes across 7 `shapes.*` subpackages and 43 console entry points declared in [pyproject.toml](../../pyproject.toml)).

- **Combined multi-page Draw.io workbook (all 7 diagrams as tabs):** [shapespyer_architecture.drawio](../diagrams/shapespyer_architecture.drawio)
- **Related developer guides:** [Developer overview](../shapespyer.md) | [shapes.basics guide](../basics.md)

---

## 1. Package & External Dependency Architecture

### 1.1 Internal Subpackage & CLI Dependency Graph

- **Image:** [01_internal_dependencies.svg](../diagrams/01_internal_dependencies.svg)
- **Editable Draw.io:** [01_internal_dependencies.drawio](../diagrams/01_internal_dependencies.drawio)

![Shapespyer Internal Subpackage & CLI Dependencies](../diagrams/01_internal_dependencies.svg)

> **Note:** At the directory level, `shapes.basics` participates in bidirectional imports with `shapes.designs`, `shapes.ioports`, and `shapes.stage` because [shapes/basics/utils.py](../../shapes/basics/utils.py) (`Generator`, `ReaderHandler`, `WriterHandler`, `StructurePlacer`) acts as a top-level workflow orchestrator inside `shapes.basics`, whereas the remaining `shapes.basics` modules (`defaults`, `globals`, `functions`, `mendeleyev`, `options`, `input`, `help`) form the lowest-level foundation layer. Meanwhile, [shapes/models/topology.py](../../shapes/models/topology.py) (`shapes.models`) has zero imports from other `shapes.*` subpackages.

<details>
<summary>Mermaid source</summary>

```mermaid
flowchart TB
    subgraph CLI["CLI and Workflow Layer (scripts/)"]
        S_GEN["Structure & SMILES CLIs (shape, smiles, densities)"]
        S_ANA["Analysis CLIs (ana-trajectory, ana-sans, ana-lipid-tails, convert-aa2cg)"]
        S_ENG["Engine Workflow CLIs (gmx-*, dlm-*, namd-*)"]
    end

    subgraph APP["Object-Oriented Project API (shapes.project)"]
        PROJ["Project, SampleModel, Structure, Species, Buffer, Analysis"]
        PFILES["files: AppFileManager, Library, Config, Job, Gromacs"]
    end

    subgraph MID["Domain Builders, Mapping & I/O"]
        CGMAP["shapes.cgmap (CoarseGrainer, MoleculeMapper, MartiniMapConverter)"]
        DESIGNS["shapes.designs (Ring, Ball, Rod, Layer, Lattice, Smiles)"]
        IOPORTS["shapes.ioports (ioFile, Topology, Trajectory, Frame, GRO/PDB/DCD/DLM/DLP)"]
        MODELS["shapes.models (MoleculeTopology - standalone)"]
    end

    subgraph CORE["Core Representation & Configuration"]
        STAGE["shapes.stage (Vec3, Atom, AtomSet, Molecule, Residue, MoleculeSet, MolecularSystem)"]
        BASICS_CFG["shapes.basics foundation (Defaults, Options, InputParser, Chemistry, functions, globals)"]
        BASICS_GEN["shapes.basics.utils orchestrator (Generator, ReaderHandler, WriterHandler, StructurePlacer)"]
    end

    S_GEN --> BASICS_GEN
    S_GEN --> BASICS_CFG
    S_ANA --> CGMAP
    S_ANA --> IOPORTS
    S_ANA --> STAGE
    S_ANA --> BASICS_CFG
    S_ENG --> IOPORTS
    S_ENG --> STAGE
    S_ENG --> BASICS_CFG

    PROJ --> PFILES
    PROJ --> BASICS_GEN
    PROJ --> BASICS_CFG
    PROJ --> DESIGNS
    PROJ --> IOPORTS
    PROJ --> STAGE

    BASICS_GEN --> DESIGNS
    BASICS_GEN --> IOPORTS
    BASICS_GEN --> STAGE
    BASICS_GEN --> BASICS_CFG

    CGMAP --> IOPORTS
    CGMAP --> STAGE
    CGMAP --> BASICS_CFG

    DESIGNS --> IOPORTS
    DESIGNS --> STAGE
    DESIGNS --> BASICS_CFG

    IOPORTS --> STAGE
    IOPORTS --> BASICS_CFG

    STAGE --> BASICS_CFG
```

</details>

---

### 1.2 External Library & Simulation Engine Dependencies

- **Image:** [02_external_dependencies.svg](../diagrams/02_external_dependencies.svg)
- **Editable Draw.io:** [02_external_dependencies.drawio](../diagrams/02_external_dependencies.drawio)

![Shapespyer External Library & Simulation Engine Dependencies](../diagrams/02_external_dependencies.svg)

<details>
<summary>Mermaid source</summary>

```mermaid
flowchart LR
    subgraph Shapespyer["Shapespyer Subpackages"]
        SP_BASICS["shapes.basics"]
        SP_STAGE["shapes.stage"]
        SP_IOPORTS["shapes.ioports"]
        SP_DESIGNS["shapes.designs"]
        SP_CGMAP["shapes.cgmap"]
        SP_PROJECT["shapes.project"]
        SP_SCRIPTS["scripts/*"]
    end

    subgraph PyDeps["External Python Libraries"]
        NUMPY["numpy"]
        SCIPY["scipy"]
        YAML["pyyaml"]
        SINCCITY["sinccity (SANS)"]
        MDTRAJ["mdtraj"]
        PDBFIXER["pdbfixer + openmm (protein extra)"]
        VIZ["matplotlib + nglview + tqdm"]
        SYS["psutil + platformdirs + pooch + requests + typeguard + docopt"]
    end

    subgraph Engines["External MD / Visualization Engines"]
        GMX["GROMACS (gmx)"]
        DLM["DL_MESO (DPD)"]
        DLP["DL_POLY"]
        NAMD["NAMD + VMD"]
    end

    SP_DESIGNS --> NUMPY
    SP_IOPORTS --> NUMPY
    SP_STAGE --> NUMPY
    SP_STAGE --> SCIPY
    SP_CGMAP --> NUMPY
    SP_CGMAP --> YAML
    SP_BASICS --> NUMPY
    SP_BASICS --> SCIPY
    SP_BASICS --> YAML

    SP_PROJECT --> NUMPY
    SP_PROJECT --> YAML
    SP_PROJECT --> SINCCITY
    SP_PROJECT --> VIZ
    SP_PROJECT --> SYS
    SP_PROJECT -. "subprocess staging" .-> GMX

    SP_SCRIPTS --> MDTRAJ
    SP_SCRIPTS --> PDBFIXER
    SP_SCRIPTS --> SINCCITY
    SP_SCRIPTS --> VIZ
    SP_SCRIPTS --> SYS
    SP_SCRIPTS -. "CLI / bash workflows" .-> GMX
    SP_SCRIPTS -. "CLI workflows" .-> DLM
    SP_SCRIPTS -. "I/O & setup" .-> DLP
    SP_SCRIPTS -. "CLI workflows" .-> NAMD
```

</details>

---

### 1.3 Subpackage Import Summary

| Source Package | Internal `shapes.*` Targets (Module Edges) | External Packages Imported |
| :--- | :--- | :--- |
| `scripts` | `shapes.basics`, `shapes.ioports`, `shapes.stage`, `shapes.cgmap` | `docopt`, `matplotlib`, `mdtraj`, `numpy`, `openmm`, `pdbfixer`, `psutil`, `scipy`, `sinccity`, `tqdm`, `yaml` |
| `shapes.project` | `shapes.basics` (7), `shapes.ioports` (3), `shapes.stage` (2), `shapes.designs` (1) | `matplotlib`, `nglview`, `numpy`, `platformdirs`, `pooch`, `psutil`, `requests`, `sinccity`, `tqdm`, `typeguard`, `yaml` |
| `shapes.cgmap` | `shapes.ioports` (6), `shapes.stage` (5), `shapes.basics` (3) | `numpy`, `yaml` |
| `shapes.designs` | `shapes.stage` (15), `shapes.basics` (10), `shapes.ioports` (1) | `numpy` |
| `shapes.ioports` | `shapes.stage` (19), `shapes.basics` (13) | `numpy` |
| `shapes.stage` | `shapes.basics` (18) | `numpy`, `scipy` |
| `shapes.basics` | `shapes.stage` (5), `shapes.designs` (4), `shapes.ioports` (3) *(all via `utils.py`)* | `numpy`, `scipy`, `yaml` |
| `shapes.models` | *(none)* | *(stdlib only)* |

---

## 2. Subsystem UML Class Diagrams

### 2.1 Molecular Representation, Coarse-Graining & Models (`shapes.stage`, `shapes.cgmap`, `shapes.models`)

- **Image:** [03_stage_cgmap_models_classes.svg](../diagrams/03_stage_cgmap_models_classes.svg)
- **Editable Draw.io:** [03_stage_cgmap_models_classes.drawio](../diagrams/03_stage_cgmap_models_classes.drawio)
- **Modules:** [protovector.py](../../shapes/stage/protovector.py), [protoatom.py](../../shapes/stage/protoatom.py), [protoatomset.py](../../shapes/stage/protoatomset.py), [protomolecule.py](../../shapes/stage/protomolecule.py), [protoresidue.py](../../shapes/stage/protoresidue.py), [protomoleculeset.py](../../shapes/stage/protomoleculeset.py), [protomolecularsystem.py](../../shapes/stage/protomolecularsystem.py), [coarse_grainer.py](../../shapes/cgmap/coarse_grainer.py), [molecule_mapper.py](../../shapes/cgmap/molecule_mapper.py), [martini_converter.py](../../shapes/cgmap/martini_converter.py), [topology.py](../../shapes/models/topology.py).

![Molecular Stage, Coarse-Graining & Topology Model Classes](../diagrams/03_stage_cgmap_models_classes.svg)

<details>
<summary>Mermaid source</summary>

```mermaid
classDiagram
    class Vec3 {
        +copy()
        +norm()
        +dot()
        +cross()
    }
    class Atom {
        +setIndex()
        +getName()
        +getCoords()
        +setCoords()
        +copy()
    }
    class AtomSet {
        +addItem()
        +popItem()
        +setElemCSL()
        +setBoneBeg()
        +copy()
    }
    class Molecule {
        +makeWhole()
        +unwrapPBC()
        +refresh()
        +updateRvecs()
        +copy()
    }
    class Residue {
        +addItem()
        +from_atoms()$
        +group_atoms()$
    }
    class MoleculeSet {
        +addItem()
        +setSample()
        +setMass()
        +setMassElems()
        +copy()
    }
    class MolecularSystem {
        +getNitems()
        +getNspecies()
        +getSpecies()
        +getMass()
        +copy()
    }
    class MoleculeMapper {
        +from_file()$
        +get_bead_info()
        +get_bonds_for_bead()
        +get_beads_for_residue()
        +is_valid_residue()
    }
    class MartiniMapConverter {
        +from_file()$
        +parse_map_str()
        +sort_beads_as_martini()
        +update_from_itp()
        +to_dict()
    }
    class CoarseGrainer {
        +coarse_grain_trajectory()
        +coarse_grain_structure()
        +create_cg_system()
        +set_cgmol_elems()
        +water_cg_molset()
    }
    class MoleculeTopology {
        +from_file()$
        +to_dict()
    }

    Atom *-- Vec3 : position / velocity
    Atom <|-- AtomSet
    AtomSet o-- Atom : items
    AtomSet <|-- Molecule
    Residue o-- Atom : atoms
    Molecule *-- Residue : residues
    MoleculeSet *-- Molecule : molecules
    MolecularSystem *-- MoleculeSet : species sets
    CoarseGrainer --> MoleculeMapper : uses mapping
    CoarseGrainer --> MolecularSystem : transforms AA to CG
    MartiniMapConverter ..> MoleculeMapper : produces YAML dict
```

</details>

---

### 2.2 File, Topology, Frame & Trajectory I/O (`shapes.ioports`)

- **Image:** [04_ioports_classes.svg](../diagrams/04_ioports_classes.svg)
- **Editable Draw.io:** [04_ioports_classes.drawio](../diagrams/04_ioports_classes.drawio)
- **Modules:** [iofiles.py](../../shapes/ioports/iofiles.py), [iogro.py](../../shapes/ioports/iogro.py), [iopdb.py](../../shapes/ioports/iopdb.py), [ioconfig.py](../../shapes/ioports/ioconfig.py), [iofield.py](../../shapes/ioports/iofield.py), [iodcd.py](../../shapes/ioports/iodcd.py), [iohistory.py](../../shapes/ioports/iohistory.py), [ioxyz.py](../../shapes/ioports/ioxyz.py), [iotop.py](../../shapes/ioports/iotop.py), [ioframe.py](../../shapes/ioports/ioframe.py), [iotraj.py](../../shapes/ioports/iotraj.py), [smiles.py](../../shapes/designs/smiles.py).

![File, Topology, Frame & Trajectory I/O Classes](../diagrams/04_ioports_classes.svg)

<details>
<summary>Mermaid source</summary>

```mermaid
classDiagram
    class ioFile {
        +open()
        +read()
        +close()
        +is_open()
        +is_rmode()
        +is_wmode()
    }
    class groFile
    class pdbFile
    class CONFIGFile
    class FIELDFile
    class DCDFile
    class HISTORYFile
    class smlFile

    class Topology {
        <<abstract>>
        +residues()
        +atoms()
        +beads()
        +read()*
        +write()*
    }
    class ITPTopology
    class PSFTopology
    class TopProperty {
        <<abstract>>
        +is_valid_dict()
        +to_dict()
    }
    class TopAtom
    class TopIndices
    class TopologyParameters

    class Trajectory {
        <<abstract>>
        +register_trajectory_type()$
        +from_file()$
        +number_of_atoms()
        +number_of_frames()
        +read()*
    }
    class DCDTrajectory
    class DLMHISTORYTrajectory
    class DLPHISTORYTrajectory

    class Frame {
        <<abstract>>
        +register_frame_type()$
        +from_coordinates()$
        +cell_params()
        +min_max_dims()
    }
    class DCDFrame
    class DLMFrame
    class DLPFrame
    class CellParameters
    class FrameMolSys

    ioFile <|-- groFile
    ioFile <|-- pdbFile
    ioFile <|-- CONFIGFile
    ioFile <|-- FIELDFile
    ioFile <|-- DCDFile
    ioFile <|-- HISTORYFile
    ioFile <|-- smlFile
    ioFile <|-- Topology
    ioFile <|-- Trajectory

    Topology <|-- ITPTopology
    Topology <|-- PSFTopology
    Topology *-- TopologyParameters
    TopProperty <|-- TopAtom
    TopProperty <|-- TopIndices
    Topology o-- TopProperty

    Trajectory <|-- DCDTrajectory
    Trajectory <|-- DLMHISTORYTrajectory
    Trajectory <|-- DLPHISTORYTrajectory
    Trajectory --> Frame : yields frames

    Frame <|-- DCDFrame
    Frame <|-- DLMFrame
    Frame <|-- DLPFrame
    Frame *-- CellParameters
    FrameMolSys o-- Frame
```

</details>

---

### 2.3 Options, Orchestration & Geometric Builders (`shapes.basics` & `shapes.designs`)

- **Image:** [05_basics_designs_classes.svg](../diagrams/05_basics_designs_classes.svg)
- **Editable Draw.io:** [05_basics_designs_classes.drawio](../diagrams/05_basics_designs_classes.drawio)
- **Modules:** [defaults.py](../../shapes/basics/defaults.py), [options.py](../../shapes/basics/options.py), [input.py](../../shapes/basics/input.py), [utils.py](../../shapes/basics/utils.py), [protoshape.py](../../shapes/designs/protoshape.py), [protolayer.py](../../shapes/designs/protolayer.py), [protolattice.py](../../shapes/designs/protolattice.py), [smiles.py](../../shapes/designs/smiles.py).

![Options, Orchestration & Geometric Builders](../diagrams/05_basics_designs_classes.svg)

<details>
<summary>Mermaid source</summary>

```mermaid
classDiagram
    class Fill {
        <<enumeration>>
    }
    class Origin {
        <<enumeration>>
    }
    class ShapeType {
        <<enumeration>>
        +is_smiles()
        +is_ball()
        +is_vesicle()
        +is_spherical()
    }
    class InputParser {
        +parseCLI()
        +list_of_strings()
        +list_of_floats()
    }
    class OptionsSerDes {
        +serialize()$
        +deserialize()$
        +dump_validated_yaml()$
        +read_validated_yaml()$
    }
    class Options {
        +shape : ShapeOptions
        +molecule : MoleculeOptions
        +lattice : LatticeOptions
        +membrane : MembraneOptions
        +flags : FlagsOptions
        +angles : AngleOptions
        +input : InputOptions
        +output : OutputOptions
        +density : DensityOptions
        +smiles : SmilesOptions
        +base : BaseOptions
    }
    class ShapeOptions
    class MoleculeOptions
    class LatticeOptions
    class MembraneOptions
    class InputOptions
    class OutputOptions
    class DensityOptions
    class SmilesOptions
    class BaseOptions

    class Generator {
        +order_species()
        +read_input()
        +generate_smiles()
        +generate_shape()
        +generate_densities()
    }
    class ReaderHandler {
        +read_input()
    }
    class WriterHandler {
        +write_output()
        +update_nmr_suffix()
        +update_rmin_suffix()
    }
    class StructurePlacer {
        +place()
    }
    class LogConfiguration

    class Ring {
        +sortMolsInserts()
        +alignMolTo()
        +make()
    }
    class Ball {
        +isVesicle()
        +getRint()
        +getLayers()
        +make()
    }
    class Rod {
        +make()
        +makeBlebs()
    }
    class Layer {
        +make()
        +create_monolayer()
        +add_protein()
    }
    class Lattice {
        +make()
    }
    class Smiles {
        +getTopology()
        +getTetraC()
    }

    Options *-- ShapeOptions
    Options *-- MoleculeOptions
    Options *-- LatticeOptions
    Options *-- MembraneOptions
    Options *-- InputOptions
    Options *-- OutputOptions
    Options *-- DensityOptions
    Options *-- SmilesOptions
    Options *-- BaseOptions
    ShapeOptions --> ShapeType
    ShapeOptions --> Fill
    BaseOptions --> Origin

    InputParser ..> Options : populates from CLI
    OptionsSerDes ..> Options : YAML ser/des

    Generator *-- Options
    Generator *-- ReaderHandler
    Generator *-- WriterHandler
    Generator --> StructurePlacer
    Generator --> Ring
    Generator --> Ball
    Generator --> Rod
    Generator --> Layer
    Generator --> Lattice
    Generator --> Smiles

    Ring <|-- Ball
    Ring <|-- Rod
```

</details>

---

### 2.4 High-Level Project Domain Model (`shapes.project`)

- **Image:** [06_project_domain_classes.svg](../diagrams/06_project_domain_classes.svg)
- **Editable Draw.io:** [06_project_domain_classes.drawio](../diagrams/06_project_domain_classes.drawio)
- **Modules:** [item.py](../../shapes/project/base/item.py), [asset.py](../../shapes/project/base/asset.py), [collection.py](../../shapes/project/base/collection.py), [project.py](../../shapes/project/project.py), [sample_model.py](../../shapes/project/sample_model.py), [structure.py](../../shapes/project/structure.py), [species.py](../../shapes/project/species.py), [layers.py](../../shapes/project/layers.py), [composition.py](../../shapes/project/composition.py), [analysis.py](../../shapes/project/analysis.py).

![High-Level Project Domain Model](../diagrams/06_project_domain_classes.svg)

<details>
<summary>Mermaid source</summary>

```mermaid
classDiagram
    class BaseItem {
        +name()
        +to_dict()
        +from_dict()$
        +subscribe()
    }
    class BaseAsset {
        +paths()
        +paths_info()
    }
    class BaseCollection~T~ {
        +append()
        +insert()
        +remove()
        +names()
    }
    class Project {
        +sample_model()
        +analysis()
        +load()$
    }
    class Summary {
        +show_report()
    }
    class SampleModel {
        +check_charges()
        +topology_files()
        +ion_batches()
        +assemble()
    }
    class Structure {
        <<abstract>>
        +recipe()*
        +assemble()
        +generate()
        +components()
    }
    class DiscreteStructure
    class RingStructure
    class BallStructure
    class VesicleStructure
    class RodStructure
    class BilayerStructure
    class MonolayerStructure
    class LatticeStructure

    class Species
    class Solvent
    class Ion
    class Component
    class Lipid
    class Surfactant
    class Components

    class Buffer
    class BufferComponent
    class Salt
    class BufferComponents

    class Composition
    class Layers
    class Lamellae

    class Analysis
    class Equilibration
    class Stage
    class ForceField
    class SansCurve
    class DataSet1D

    BaseItem <|-- BaseAsset
    BaseItem <|-- BaseCollection~T~
    BaseItem <|-- Project
    BaseItem <|-- Composition

    BaseAsset <|-- SampleModel
    BaseAsset <|-- Structure
    BaseAsset <|-- Species
    BaseAsset <|-- Buffer
    BaseAsset <|-- BufferComponent
    BaseAsset <|-- Analysis
    BaseAsset <|-- Equilibration
    BaseAsset <|-- Stage
    BaseAsset <|-- ForceField
    BaseAsset <|-- SansCurve

    Structure <|-- DiscreteStructure
    Structure <|-- LatticeStructure
    DiscreteStructure <|-- RingStructure
    DiscreteStructure <|-- BallStructure
    DiscreteStructure <|-- VesicleStructure
    DiscreteStructure <|-- RodStructure
    DiscreteStructure <|-- BilayerStructure
    DiscreteStructure <|-- MonolayerStructure

    Species <|-- Solvent
    Species <|-- Ion
    Species <|-- Component
    Component <|-- Lipid
    Component <|-- Surfactant
    BaseCollection~T~ <|-- Components
    Components o-- Component

    BufferComponent <|-- Salt
    BaseCollection~T~ <|-- BufferComponents
    BufferComponents o-- BufferComponent
    Buffer *-- Solvent
    Buffer *-- BufferComponents

    Project *-- SampleModel
    Project *-- Analysis
    Project ..> Summary
    SampleModel *-- Structure
    SampleModel *-- Buffer
    Structure *-- Components
    DiscreteStructure *-- Composition
    BallStructure *-- Layers
    VesicleStructure *-- Lamellae

    Analysis *-- Equilibration
    Analysis *-- SansCurve
    Equilibration *-- Stage
    Equilibration o-- ForceField
    SansCurve *-- DataSet1D
```

</details>

---

### 2.5 Project Persistence, Asset Library & Engine Staging (`shapes.project.files`)

- **Image:** [07_project_files_classes.svg](../diagrams/07_project_files_classes.svg)
- **Editable Draw.io:** [07_project_files_classes.drawio](../diagrams/07_project_files_classes.drawio)
- **Modules:** [config.py](../../shapes/project/files/config.py), [library.py](../../shapes/project/files/library.py), [manager.py](../../shapes/project/files/manager.py), [records.py](../../shapes/project/files/records.py), [staging.py](../../shapes/project/files/staging.py).

![Project Persistence, Asset Library & Engine Staging](../diagrams/07_project_files_classes.svg)

<details>
<summary>Mermaid source</summary>

```mermaid
classDiagram
    class NamedAsset {
        <<interface>>
        +name()
        +full_name()
    }
    class Config {
        +file()
        +app_path()
        +projects_path()
    }
    class Index {
        +get()
        +items()
        +save()
        +ensure_asset_cached()
    }
    class Library {
        +entry_dir()
        +has_entry()
        +get_entry()
        +add_entry()
        +delete_entry()
    }
    class AppFileManager {
        +locate_asset_dir()
        +locate_asset_paths()
        +config()
        +app_path()
        +projects_path()
    }
    class Job {
        +scratch()
        +log()
        +console()
        +error()
        +step()
    }
    class Gromacs {
        +insert_molecules()
        +solvate()
        +grompp()
        +mdrun()
        +rename_residue()
    }

    AppFileManager *-- Config
    Library *-- Index
    AppFileManager ..> NamedAsset : resolves asset paths
    Job --> AppFileManager : stages asset workdir
    Gromacs --> Job : runs steps in Job context
```

</details>
