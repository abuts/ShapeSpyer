Shapespyer APIs for manipulating topology files (.itp and .psf)
===============================================================

Follow the Shapespyer installation instructions: `https://simnavi.gitlab.io/shapespyer.io/installation.html <https://simnavi.gitlab.io/shapespyer.io/installation.html>`__

This notebook outlines the workflows related to molecular topologies
--------------------------------------------------------------------

Topologies define the intramolecular connectivity and interactions within a molecular system. In the ``shapespyer`` codebase, the topology-related classes reside within the ``shapes.ioports.iotop`` module. The ``Topology`` class, which serves as the base for different topology types, inherits from the ``ioFile`` class defined in ``shapes.ioports.iofiles``.

**Code Structure and Relationships:**

The core of the topology handling lies within the ``shapes.ioports`` subpackage:

1. ``shapes.ioports.iofiles.ioFile``: This class serves as an abstract base class for general file input/output operations. It provides common methods for opening, closing, and checking file status.

2. ``shapes.ioports.iotop.Topology``: This abstract base class defines the interface for all topology types. It inherits from ``ioFile`` and outlines methods for reading, writing, and storing topology data (atoms, bonds, angles, etc.).

3. ``shapes.ioports.iotop.TopologyParameters``: This data class stores the parameters extracted from a topology file or used to create one. It holds information about the molecule, atoms, bonds, angles, dihedrals, and impropers.

4. ``shapes.ioports.iotop.ITPTopology``: This class implements the ``Topology`` interface specifically for handling ITP. It provides methods to parse and write ITP file sections, such as ``[ atoms ]``, ``[ bonds ]``, ``[ angles ]``, etc.

5. ``shapes.ioports.iotop.PSFTopology``: This class implements the ``Topology`` interface for PSF (Protein Structure File) files, commonly used in CHARMM. It handles reading and writing PSF file sections.

6. ``shapes.ioports.iotop.Topology.register_topology_type``: This is a class method decorator used to add new topology types. It allows you to easily extend the system to support other topology file formats. For example, it is used to register the ``.itp`` and ``.psf`` file extensions with their respective classes.

7. ``shapes.ioports.iotop.Topology.from_file``: This class method acts as a factory. Based on the file extension, it creates an instance of the appropriate topology class (e.g., ``ITPTopology`` for ``.itp``, ``PSFTopology`` for ``.psf``).

**The topology workflow in brief:**

1. **Initialisation:** You can create a ``Topology`` object either from an existing file (using ``Topology.from_file("your_topology.itp")``) or by manually creating an instance of a specific topology class (``ITPTopology()`` or ``PSFTopology()``).

2. **Reading a Topology:** If you initialised from a file, the ``read()`` method is automatically called to parse the file and populate the ``_parameters`` attribute (an instance of ``TopologyParameters``).

3. **Accessing Topology Data:** You can access the parsed topology information through properties like ``atoms``, ``bonds``, ``angles``, ``dihedrals``, ``impropers``, ``residues``, and ``residue_names``. These properties provide a structured way to interact with the topology data.

4. **Modifying the Topology:** You can modify the topology by directly manipulating the underlying data structures (e.g., ``_parameters.bonds``).

5. **Writing a Topology:** The ``write()`` method allows you to save the topology data to a file. The format is determined by the specific topology class you are using.

**Inheritance and relationships:**

- ``ITPTopology`` and ``PSFTopology`` inherit from ``Topology``.

- ``Topology`` inherits from ``ioFile``.

- ``Topology`` uses ``TopologyParameters`` to store data.

**Diagram relationships between the involved modules and classes:**

.. image:: images/top3.png
   :alt: image.png

Topology files - overview
-------------------------

Topology files define the connectivity of atoms within a molecule, specifying bonds, angles, and other intramolecular interactions.

This section focuses on reading, converting, and writing ITP (Gromacs) and PSF (NAMD) files.

Gromacs ITP file structure
~~~~~~~~~~~~~~~~~~~~~~~~~~

ITP files are part of the Gromacs simulation *ecosytem* providing a convient way of constructing Gromacs TOP (overall topology, ``.top``) files by including several ITP files, each corresponding to a particular molecule or a subsystem (i.e. protein domain), see Gromacs maunal (`https://manual.gromacs.org/current/reference-manual/topologies/topologies.html <https://manual.gromacs.org/current/reference-manual/topologies/topologies.html>`__).

An ITP file is structured as follows:

- **Sections:** Sections are enclosed in square brackets (``[]``). A section begins with its title in between square brackets and continues until the next section is encountered.

- **Comments:** Lines beginning with a semicolon (``;``) are treated as comments and are ignored by the parser.

Key sections of an ITP File
~~~~~~~~~~~~~~~~~~~~~~~~~~~

An ITP file is organized into the following key sections:

- ``[ moleculetype ]``: Defines basic molecule characteristics.

- ``[ atoms ]``: Contains atom descriptors: ``name``, ``type``, ``charge``, ``mass``, ``index`` (within a molecule) and ``residue`` assignment.

- ``[ bonds ]``: Defines atomic connectivity through pairwise bonds.

- ``[ angles ]``: Defines angular interactions for triplets of atoms.

- ``[ dihedrals ]``: Defines dihedral (torsion) angle interactions for quadruplets of atoms.

- ``[ constraints ]``: Defines constraints applied to the molecule.

- ``[ system ]``: Provides an overall description of the system.

- ``[ molecules ]``: Specifies the number of molecules in the simulation.

A full technical description of the file type is below:

`https://manual.gromacs.org/documentation/2019/reference-manual/topologies/topology-file-formats.html <https://manual.gromacs.org/documentation/2019/reference-manual/topologies/topology-file-formats.html>`__

NAMD PSF file structure
~~~~~~~~~~~~~~~~~~~~~~~

In the NAMD simulation *ecosystem* PSF files play the same role as TOP files for Gromacs and are structured in the following way:

- **Sections:** PSF files are organised into sections recognised by their **keywords**, see below. These keywords correspond to the section titles in ITP files and indicate the type of data provided directly after a keyword.

- **Comments:** Lines beginning with an exclamation mark (``!``) are comments.

Key sections of a PSF file
~~~~~~~~~~~~~~~~~~~~~~~~~~

Similar to the ITP file structure, some of the key sections found in PSF files include:

- ``!NATOM``: Contains atom descriptors.

- ``!NBOND``: Defines the bonds between atom pairs.

- ``!NTHETA``: Defines the angles between bonded atoms.

- ``!NPHI``: Defines the dihedral angle interactions.

- ``!NIMPHI``: Defines improper dihedrals.

- ``!MOLNT``: Provides additional molecule information.

- ``!NSEG``: Defines segments.

A more detailed description of the PSF file format can be found here: `https://www.ks.uiuc.edu/Training/TutorialsOverview/namd/namd-tutorial-unix-html/node23.html <https://www.ks.uiuc.edu/Training/TutorialsOverview/namd/namd-tutorial-unix-html/node23.html>`__

----

We start with the imports needed for the code below to work:

.. code-block:: ipython3

   from shapes.ioports.iotop import create_from_dict, is_valid_dict_for_cls, update_from_dict
   from shapes.ioports.iotop import TopAtom, TopIndices, TopologyParameters, Topology, ITPTopology, PSFTopology

   from shapes.ioports.iogro import groFile
   from shapes.stage.protomoleculeset import *

   import dataclasses
   from pathlib import Path

   import json
   from pprint import pprint

Variables used below:

.. code-block:: ipython3

   itp_file = "SDS-charm36-martini.itp"
   map_file = "SDS-charm36-martini.map"
   output_dir = Path('out')
   input_dir = Path('inp')

Reading topology files
----------------------

Reading an ITP File
~~~~~~~~~~~~~~~~~~~

This section describes how to read an ITP file, using an example SDS molecule ITP obtained from the Martini website (`https://cgmartini.nl/docs/downloads/ <https://cgmartini.nl/docs/downloads/>`__).

First, example ITP content (``itp_content``) is written to a file named "demo.itp" in the output directory.

To read the ITP file, the ``Topology`` class is used. The ``Topology.from_file()`` method automatically determines the file type (ITP or PSF) based on the file extension.

This method reads the entire topology file (in this case, "demo.itp") and stores its data within either an ``ITPTopology`` or a ``PSFTopology`` object.

Internally, within the ``Topology`` class, this data is stored in the ``self.parameters`` attribute.

.. code-block:: ipython3

   itp_content = """
   ;;;;;; Martini lipid topology for sodium dodecyl sulfate
   ;
   ; Description:
   ;   A Martini model sodium dodecyl sulfate (SDS)
   ; Parameterization:
   ;   This topology was backmapped from an atomistic simulation of SDS surfactants, but has not been tested for 
   ;   other properties.
   ;

   [ moleculetype ]
   ; molname      nrexcl
     SDS         1

   [ atoms ]
   ; id 	type 	resnr 	residu 	atom 	cgnr 	charge   mass
     1        Qa      1  SDS    SO3     1       -1.0        96.0576  
     2        C1      1  SDS    C1      2          0        56.108
     3        C1      1  SDS    C2      3          0        56.108
     4        C1      1  SDS    C4      4          0        57.116

   [ bonds ]
   ; i j 	funct 	length 	force.c.
     1  2 	1 	0.404 	10000
     2  3 	1 	0.47 	1250
     3  4 	1 	0.47 	1250

   [ angles ]
   ; i j k 	funct 	angle 	force.c.
     1  2  3 	2 	170.0 	15.0
     2  3  4 	2 	180.0 	25.0
   """
   output_dir.joinpath('demo.itp').write_text(itp_content)

   # Using the Topology class
   itp = Topology.from_file('out/demo.itp')

   print(itp.residues)
   print(itp.residue_names)
   print("Atoms:", itp.atoms)
   print("Bonds:", itp.bonds)
   print("Angles:", itp.angles)

.. code-block:: text

   [{'name': 'SDS', 'indx': 1}]
   ['SDS']
   Atoms: [TopAtom(name='SO3', type='Qa', mass=96.0576, charge=-1.0, group=1, residue={'name': 'SDS', 'indx': 1}, segment=''), TopAtom(name='C1', type='C1', mass=56.108, charge=0.0, group=2, residue={'name': 'SDS', 'indx': 1}, segment=''), TopAtom(name='C2', type='C1', mass=56.108, charge=0.0, group=3, residue={'name': 'SDS', 'indx': 1}, segment=''), TopAtom(name='C4', type='C1', mass=57.116, charge=0.0, group=4, residue={'name': 'SDS', 'indx': 1}, segment='')]
   Bonds: [TopIndices(indx=(0, 1), func=1, fprm=(0.404, 10000.0), name='SO3-C1', type='Qa-C1'), TopIndices(indx=(1, 2), func=1, fprm=(0.47, 1250.0), name='C1-C2', type='C1-C1'), TopIndices(indx=(2, 3), func=1, fprm=(0.47, 1250.0), name='C2-C4', type='C1-C1')]
   Angles: [TopIndices(indx=(0, 1, 2), func=2, fprm=(170.0, 15.0), name='SO3-C1-C2', type='Qa-C1-C1'), TopIndices(indx=(1, 2, 3), func=2, fprm=(180.0, 25.0), name='C1-C2-C4', type='C1-C1-C1')]

Explanation of the output:
~~~~~~~~~~~~~~~~~~~~~~~~~~

The output provides information extracted from the ITP file, organised as follows:

Residues
~~~~~~~~

- ``itp.residues``: A dictionary mapping residue names (strings) to residue IDs (integers). For this example, it would likely be something like ``{'SDS': 1}``.

- ``itp.residue_names``: A list of all residue names in the topology. In this case, it would be ``['SDS']``.

Atoms (or beads)
~~~~~~~~~~~~~~~~

``itp.atoms`` / ``itp.beads``: A list of dataclass objects ``TopAtom`` containing information about each atom (or bead):

- ``name`` (str): The atom (bead) name (e.g., "SO3").

- ``type`` (str): The atom (bead) type (e.g., "Qa", "C1").

- ``charge`` (float): The atom (bead) charge (e.g., -1.0 for "SO3").

- ``mass`` (float): The atom (bead) mass (e.g., 96.0576 for "SO3").

- ``group`` (int): The charge group index the atom (bead) belongs to.

- ``residue`` (dict): A dictionary containing the residue name and index to which the atom (bead) belongs to (e.g., ``{'name': 'SDS', 'indx': 1}``).

Bonds
~~~~~

``itp.bonds``: A list of dataclass objects ``TopIndices``, where each object represents a bond and contains:

- ``name`` (str): Bond name based on the names of the two bonded atoms: ``atom_name1-atom_name2``.

- ``type`` (str): Bond type based on the types of the two bonded atoms: ``atom_type1-atom_type2``.

- ``indx`` (int, int): 1-based indices of the two atoms connected by the bond.

- ``func`` -1: The index (ID) of the bond function type in Gromacs .itp file.

- ``fprm`` (list): A list containing the bond parameters, e.g. target angle (in degrees) and force constant.

Angles
~~~~~~

``itp.angles``: A list of dataclass objects ``TopIndices``, where each object represents an angle and contains:

- ``name`` (str): Angle name constructed analogously to bond names.

- ``type`` (str): Angle type constructed analogously to bond types.

- ``indx`` (int, int, int): 1-based indices of the triplet of bonded atoms restrained to form the angle.

- ``func`` -1: The index (ID) of the angle function type in Gromacs .itp file.

- ``fprm`` (list): A list containing the angle parameters, e.g. target angle (in degrees) and force constant.

Dihedrals
~~~~~~~~~

``itp.dihedrals``: A list of dataclass objects ``TopIndices``, where each object represents a dihedral (torsion) angle, with the parameters arranged similarly to how bonds and angles are constructed but involving 4 atoms.

2. Reading a PSF File
~~~~~~~~~~~~~~~~~~~~~

The example PSF content (``psf_content``) is written to a file named "demo.psf" in the output directory.

Unlike the ITP file example, which used the generic ``Topology`` class, this example demonstrates reading a PSF file using the dedicated ``PSFTopology`` class. This can be done in two ways:

1. Directly instantiating the class with the file path: ``psf = PSFTopology('out/demo.psf')``

2. Using the ``from_file()`` method with the file path: ``psf = PSFTopology.from_file('out/demo.psf')``

The ``ITPTopology`` class also supports both of these methods for reading ITP files.

The ``PSFTopology`` class reads the entire PSF file ("demo.psf" in this case) and stores the topology data within the ``self.parameters`` attribute.

.. code-block:: ipython3

   psf_content = """

   1 !NTITLE
    REMARKS TEST PSF FILE

   4 !NATOM
   1 MAIN 1 MOL A1 A  0.5 12.0
   2 MAIN 1 MOL A2 A -0.5 12.0
   3 MAIN 1 MOL A3 A  0.3 12.0
   4 MAIN 1 MOL A4 A -0.3 12.0

   3 !NBOND
   1 2 2 3 3 4

   2 !NTHETA
   1 2 3  2 3 4

   1 !NPHI
   1 2 3 4

   1 !NIMPHI
   2 1 4 3
   """
   output_dir.joinpath('demo.psf').write_text(psf_content)

   # Using the PSF class
   #psf = PSFTopology('out/demo.psf')
   psf = PSFTopology.from_file('out/demo.psf')
   #psf.read()

   print(psf.parameters) #.remarks)

   print(psf.residues)
   print(psf.residue_names)
   print("\nAtoms:\n",psf.atoms)
   print("\nBonds:\n", psf.bonds)
   print("\nAngles:\n", psf.angles)
   print("\nDihedrals:\n", psf.dihedrals)
   print("\nImpropers:\n", psf.impropers)

.. code-block:: text

   TopologyParameters::
     remarks = [
       'REMARKS TEST PSF FILE'
     ]
     atoms = [
       TopAtom(name='A1', type='A', mass=12.0, charge=0.5, group=1, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
       TopAtom(name='A2', type='A', mass=12.0, charge=-0.5, group=2, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
       TopAtom(name='A3', type='A', mass=12.0, charge=0.3, group=3, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
       TopAtom(name='A4', type='A', mass=12.0, charge=-0.3, group=4, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
     ]
     bonds = [
       TopIndices(indx=(0, 1), func=-1, fprm='None', name='A1-A2', type='A-A')
       TopIndices(indx=(1, 2), func=-1, fprm='None', name='A2-A3', type='A-A')
       TopIndices(indx=(2, 3), func=-1, fprm='None', name='A3-A4', type='A-A')
     ]
     angles = [
       TopIndices(indx=(0, 1, 2), func=-1, fprm='None', name='A1-A2-A3', type='A-A-A')
       TopIndices(indx=(1, 2, 3), func=-1, fprm='None', name='A2-A3-A4', type='A-A-A')
     ]
     dihedrals = [
       TopIndices(indx=(0, 1, 2, 3), func=-1, fprm='None', name='A1-A2-A3-A4', type='A-A-A-A')
     ]
     impropers = [
       TopIndices(indx=(1, 0, 3, 2), func=-1, fprm='None', name='A2-A1-A4-A3', type='A-A-A-A')
     ]

   [{'name': 'MOL', 'indx': 1}]
   ['MOL']

   Atoms:
    [TopAtom(name='A1', type='A', mass=12.0, charge=0.5, group=1, residue={'name': 'MOL', 'indx': 1}, segment='MAIN'), TopAtom(name='A2', type='A', mass=12.0, charge=-0.5, group=2, residue={'name': 'MOL', 'indx': 1}, segment='MAIN'), TopAtom(name='A3', type='A', mass=12.0, charge=0.3, group=3, residue={'name': 'MOL', 'indx': 1}, segment='MAIN'), TopAtom(name='A4', type='A', mass=12.0, charge=-0.3, group=4, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')]

   Bonds:
    [TopIndices(indx=(0, 1), func=-1, fprm='None', name='A1-A2', type='A-A'), TopIndices(indx=(1, 2), func=-1, fprm='None', name='A2-A3', type='A-A'), TopIndices(indx=(2, 3), func=-1, fprm='None', name='A3-A4', type='A-A')]

   Angles:
    [TopIndices(indx=(0, 1, 2), func=-1, fprm='None', name='A1-A2-A3', type='A-A-A'), TopIndices(indx=(1, 2, 3), func=-1, fprm='None', name='A2-A3-A4', type='A-A-A')]

   Dihedrals:
    [TopIndices(indx=(0, 1, 2, 3), func=-1, fprm='None', name='A1-A2-A3-A4', type='A-A-A-A')]

   Impropers:
    [TopIndices(indx=(1, 0, 3, 2), func=-1, fprm='None', name='A2-A1-A4-A3', type='A-A-A-A')]

Explanation of the output:
~~~~~~~~~~~~~~~~~~~~~~~~~~

The code reads the PSF file and prints the extracted information. Here's a breakdown of the output:

Residues
~~~~~~~~

- ``psf.residues``: A list of dictionaries, where each dictionary represents a residue. In this example, it would be ``[{'name': 'MOL', 'indx': 1}]``.

- ``psf.residue_names``: A list of residue names.

Atoms
~~~~~

``psf.atoms``: A list of data class objects, each representing an atom or CG bead:

- ``name`` (str): The atom name (e.g., 'A1', 'A2', 'A3').

- ``type`` (str): The atom type (e.g., 'A'). Note that several atoms with different indices may have the same type.

- ``charge`` (float): The atom's charge (e.g., 0.5, -0.5).

- ``mass`` (float): The atom's mass (e.g., 12.0).

- ``segment`` (str): The segment name (e.g., 'MAIN').

- ``residue`` (dict): A dictionary containing the residue name and index (e.g., ``{'name': 'MOL', 'indx': 1}``).

Bonds
~~~~~

``psf.bonds``: A list of dataclass objects, where each object represents a bond and contains:

- ``name`` (str): Bond name based on the names of the two bonded atoms: ``atom_name1-atom_name2``.

- ``type`` (str): Bond type based on the types of the two bonded atoms: ``atom_type1-atom_type2``.

- ``indx`` (int, int): 1-based indices of the two atoms connected by the bond.

- ``func`` -1: The index (ID) of the bond function type in Gromacs .itp file (undefined in PSF format).

- ``fprm`` (list): A list containing the bond parameters, e.g. target bond length and force constant.

Angles
~~~~~~

``psf.angles``: A list of dataclass objects, where each object represents an angle and contains:

- ``name`` (str): Angle name constructed analogously to bond names.

- ``type`` (str): Angle type constructed analogously to bond types.

- ``indx`` (int, int, int): 1-based indices of the triplet of bonded atoms restrained to form the angle.

- ``func`` -1: The index (ID) of function type in Gromacs .itp file (undefined in PSF format).

- ``fprm`` (list): A list containing the angle parameters, target angle (in degrees) and force constant.

Dihedrals & Impropers
~~~~~~~~~~~~~~~~~~~~~

``psf.dihedrals``: A list of dataclass objects, where each object represents a dihedral (torsion) angle, with the parameters arranged similarly to how bonds and angles are constructed but involving 4 atoms.

Creating and writing topology files
-----------------------------------

Writing existing topology data
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

If a topology object (either ``PSFTopology`` or ``ITPTopology``) already contains data, it can be written to a file using the ``.write()`` method. To create a new file, you must supply the ``mode='w'`` argument.

.. code-block:: ipython3

   psf = PSFTopology('out/demo.psf')  # Opens 'demo.psf' 
   #psf = PSFTopology.from_file('out/demo.psf')  # Opens 'demo.psf' 
   psf.write() # Writes to 'demo.psf' - In this case the file is essentialy copied to itself
   print(Path('out/demo.psf').read_text())

   new_psf = PSFTopology("out/new.psf", mode='w')  # Creates 'new.psf'
   new_psf.parameters = psf.parameters  # Copies the data from 'demo.psf'
   new_psf.write() # Writes to 'new.psf'
   print(Path('out/new.psf').read_text())

.. code-block:: text

   PSF

          1 !NTITLE
    REMARKS TEST PSF FILE
    REMARKS Generated by Shapespyer

          4 !NATOM
          1 MAIN    1 MOL  A1   A      0.500000    12.0000
          2 MAIN    1 MOL  A2   A     -0.500000    12.0000
          3 MAIN    1 MOL  A3   A      0.300000    12.0000
          4 MAIN    1 MOL  A4   A     -0.300000    12.0000

          3 !NBOND: bonds
          1       2       2       3       3       4

          2 !NTHETA: angles
          1       2       3       2       3       4

          1 !NPHI: dihedrals
          1       2       3       4

          1 !NIMPHI: impropers
          2       1       4       3

          0 !NDON: donors

          0 !NACC: acceptors

          0 !NNB

   PSF

          1 !NTITLE
    REMARKS TEST PSF FILE
    REMARKS Generated by Shapespyer

          4 !NATOM
          1 MAIN    1 MOL  A1   A      0.500000    12.0000
          2 MAIN    1 MOL  A2   A     -0.500000    12.0000
          3 MAIN    1 MOL  A3   A      0.300000    12.0000
          4 MAIN    1 MOL  A4   A     -0.300000    12.0000

          3 !NBOND: bonds
          1       2       2       3       3       4

          2 !NTHETA: angles
          1       2       3       2       3       4

          1 !NPHI: dihedrals
          1       2       3       4

          1 !NIMPHI: impropers
          2       1       4       3

          0 !NDON: donors

          0 !NACC: acceptors

          0 !NNB

Creating new topology data and writing it to a file
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

You can also create new topology data from scratch and then write it to a file. This involves creating a new topology object and populating its ``atoms``, ``bonds``, ``angles``, etc., attributes.

This example demonstrates how to add atoms (atoms) and bonds to a ``PSFTopology`` object. The indices in tuple (``idx1``, ``idx2``) in the ``bonds`` dictionary are 0-based (unlike both ITP and PSF files), corresponding to the order of atoms in the ``atoms`` list. The function list ``func`` in the ``bonds`` dictionary contains information about the bond function type, target bond length, and force constant, however, this function data will not be written to the PSF file because the PSF format does not store it unlike ITP files.

.. code-block:: ipython3

   # Create new PSF
   new_psf = PSFTopology(fpath='out/new.psf', mode='w')

   atom = {'name': 'C1', 'type': 'C', 'mass': 12.0, 'charge': -0.3, 'group': 1, 'segment':'', 'residue': {'name': 'MOL', 'indx': 1}}
   new_psf.atoms.append(TopAtom(**atom))
   new_psf.atoms.append(TopAtom(**{'name': 'C2', 'type': 'C', 'charge':  0.3, 'mass': 12.0, 'residue': {'name': 'MOL', 'indx': 1}, 'group': 1}))
   new_psf.atoms.append(TopAtom(**{'name': 'C3', 'type': 'C', 'charge':  0.0, 'mass': 12.0, 'residue': {'name': 'MOL', 'indx': 1}, 'group': 2}))
   new_psf.bonds.append(TopIndices(**{
       "name": "C1-C2",
       "type": "C-C",
       "indx": (0,1),
       "func": 1,
       "fprm": [0.15, 1000.0]  
   }))
   new_psf.bonds.append(TopIndices(**{
       "name": "C2-C3",
       "type": "C-C",
       "indx": (1,2),
       "func": 1,
       "fprm": [0.15, 1250.0]  
   }))
   new_psf.angles.append(TopIndices(**{
       "name": "C1-C2-C2",
       "type": "C-C-C",
       "indx": (0,1,2),
       "func": 1,
       "fprm": [180.0, 500.0]  
   }))

   # Write to file
   new_psf.write()

   # Show generated content
   print(Path('out/new.psf').read_text())

.. code-block:: text

   PSF

          1 !NTITLE
    REMARKS Generated by Shapespyer

          3 !NATOM
          1         1 MOL  C1   C     -0.300000    12.0000
          2         1 MOL  C2   C      0.300000    12.0000
          3         1 MOL  C3   C      0.000000    12.0000

          2 !NBOND: bonds
          1       2       2       3

          1 !NTHETA: angles
          1       2       3

          0 !NPHI: dihedrals

          0 !NIMPHI: impropers

          0 !NDON: donors

          0 !NACC: acceptors

          0 !NNB

Converting between formats
--------------------------

This code demonstrates how to convert an existing ITP topology file to a PSF file. It reads an ITP file and then writes the equivalent information to a new PSF file.

.. code-block:: ipython3

   # Read ITP and write as PSF
   itp = ITPTopology.from_file('out/demo.itp', "r")
   psf = PSFTopology('out/converted.psf', 'w')
   psf.parameters = itp.parameters  
   psf.write()

   print(psf.parameters)
   print(Path('out/converted.psf').read_text())

.. code-block:: text

   TopologyParameters::
     remarks = [
       'REMARKS Generated by Shapespyer'
     ]
     atoms = [
       TopAtom(name='SO3', type='Qa', mass=96.0576, charge=-1.0, group=1, residue={'name': 'SDS', 'indx': 1}, segment='')
       TopAtom(name='C1', type='C1', mass=56.108, charge=0.0, group=2, residue={'name': 'SDS', 'indx': 1}, segment='')
       TopAtom(name='C2', type='C1', mass=56.108, charge=0.0, group=3, residue={'name': 'SDS', 'indx': 1}, segment='')
       TopAtom(name='C4', type='C1', mass=57.116, charge=0.0, group=4, residue={'name': 'SDS', 'indx': 1}, segment='')
     ]
     bonds = [
       TopIndices(indx=(0, 1), func=1, fprm=(0.404, 10000.0), name='SO3-C1', type='Qa-C1')
       TopIndices(indx=(1, 2), func=1, fprm=(0.47, 1250.0), name='C1-C2', type='C1-C1')
       TopIndices(indx=(2, 3), func=1, fprm=(0.47, 1250.0), name='C2-C4', type='C1-C1')
     ]
     angles = [
       TopIndices(indx=(0, 1, 2), func=2, fprm=(170.0, 15.0), name='SO3-C1-C2', type='Qa-C1-C1')
       TopIndices(indx=(1, 2, 3), func=2, fprm=(180.0, 25.0), name='C1-C2-C4', type='C1-C1-C1')
     ]
     dihedrals = []
     impropers = []

   PSF

          1 !NTITLE
    REMARKS Generated by Shapespyer

          4 !NATOM
          1         1 SDS  SO3  Qa    -1.000000    96.0576
          2         1 SDS  C1   C1     0.000000    56.1080
          3         1 SDS  C2   C1     0.000000    56.1080
          4         1 SDS  C4   C1     0.000000    57.1160

          3 !NBOND: bonds
          1       2       2       3       3       4

          2 !NTHETA: angles
          1       2       3       2       3       4

          0 !NPHI: dihedrals

          0 !NIMPHI: impropers

          0 !NDON: donors

          0 !NACC: acceptors

          0 !NNB

Explanation of the output:
~~~~~~~~~~~~~~~~~~~~~~~~~~

1. **Read ITP:** The code first reads the ITP file ("demo.itp") using ``ITPTopology.from_file()``. The resulting ``itp`` object now contains the topology information from the ITP file.

2. **Create PSF Object:** A new ``PSFTopology`` object is created, specifying the output file name ("converted.psf") and the write mode ("w" to create a new file)

3. **Transfer Parameters:** The crucial step is transferring the topology parameters from the ITP object to the PSF object. This is done by assigning ``itp.parameters`` to ``psf.parameters``. This copies the relevant data structures containing atoms, bonds, angles, etc., from the ITP representation to the PSF representation.

4. **Write PSF:** The ``psf.write()`` method then writes the data stored in the ``psf`` object to the "converted.psf" file in the PSF format.

Converting between formats
--------------------------

This code demonstrates how to convert a PSF topology file to an ITP file. It reads an existing PSF file and then writes the equivalent information to a new ITP file.

.. code-block:: ipython3

   # Read PSF and write as ITP
   psf = PSFTopology.from_file('out/demo.psf', "r")

   print(psf.parameters)

   itp = ITPTopology('out/converted.itp', 'w')
   itp.parameters = psf.parameters #.copy()
   itp.write()

   print(Path('out/converted.itp').read_text())
   print(itp.parameters)

.. code-block:: text

   TopologyParameters::
     remarks = [
       'REMARKS TEST PSF FILE'
     ]
     atoms = [
       TopAtom(name='A1', type='A', mass=12.0, charge=0.5, group=1, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
       TopAtom(name='A2', type='A', mass=12.0, charge=-0.5, group=2, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
       TopAtom(name='A3', type='A', mass=12.0, charge=0.3, group=3, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
       TopAtom(name='A4', type='A', mass=12.0, charge=-0.3, group=4, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
     ]
     bonds = [
       TopIndices(indx=(0, 1), func=-1, fprm='None', name='A1-A2', type='A-A')
       TopIndices(indx=(1, 2), func=-1, fprm='None', name='A2-A3', type='A-A')
       TopIndices(indx=(2, 3), func=-1, fprm='None', name='A3-A4', type='A-A')
     ]
     angles = [
       TopIndices(indx=(0, 1, 2), func=-1, fprm='None', name='A1-A2-A3', type='A-A-A')
       TopIndices(indx=(1, 2, 3), func=-1, fprm='None', name='A2-A3-A4', type='A-A-A')
     ]
     dihedrals = [
       TopIndices(indx=(0, 1, 2, 3), func=-1, fprm='None', name='A1-A2-A3-A4', type='A-A-A-A')
     ]
     impropers = [
       TopIndices(indx=(1, 0, 3, 2), func=-1, fprm='None', name='A2-A1-A4-A3', type='A-A-A-A')
     ]

   ; Generated by Shapespyer

   [ moleculetype ]
   ; name    nrexcl
   MOL        3

   [ atoms ]
   ;  id     type resid/name aname cgnr charge mass
       1        A    1 MOL  A1       1    0.50000     12.0
       2        A    1 MOL  A2       2   -0.50000     12.0
       3        A    1 MOL  A3       3    0.30000     12.0
       4        A    1 MOL  A4       4   -0.30000     12.0

   [ bonds ]
   ;   ai     aj  func    params
        1      2  -1 
        2      3  -1 
        3      4  -1 

   [ angles ]
   ;   ai     aj     ak  func    params
        1      2      3  -1 
        2      3      4  -1 

   [ dihedrals ]
   ; proper dihedrals
   ;   ai     aj     ak     al  func    params
        1      2      3      4  -1 

   [ dihedrals ]
   ; improper dihedrals
   ;   ai     aj     ak     al  func    params
        2      1      4      3  -1 

   TopologyParameters::
     remarks = [
       'REMARKS TEST PSF FILE'
     ]
     atoms = [
       TopAtom(name='A1', type='A', mass=12.0, charge=0.5, group=1, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
       TopAtom(name='A2', type='A', mass=12.0, charge=-0.5, group=2, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
       TopAtom(name='A3', type='A', mass=12.0, charge=0.3, group=3, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
       TopAtom(name='A4', type='A', mass=12.0, charge=-0.3, group=4, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
     ]
     bonds = [
       TopIndices(indx=(0, 1), func=-1, fprm='None', name='A1-A2', type='A-A')
       TopIndices(indx=(1, 2), func=-1, fprm='None', name='A2-A3', type='A-A')
       TopIndices(indx=(2, 3), func=-1, fprm='None', name='A3-A4', type='A-A')
     ]
     angles = [
       TopIndices(indx=(0, 1, 2), func=-1, fprm='None', name='A1-A2-A3', type='A-A-A')
       TopIndices(indx=(1, 2, 3), func=-1, fprm='None', name='A2-A3-A4', type='A-A-A')
     ]
     dihedrals = [
       TopIndices(indx=(0, 1, 2, 3), func=-1, fprm='None', name='A1-A2-A3-A4', type='A-A-A-A')
     ]
     impropers = [
       TopIndices(indx=(1, 0, 3, 2), func=-1, fprm='None', name='A2-A1-A4-A3', type='A-A-A-A')
     ]

Modifying a Topology
~~~~~~~~~~~~~~~~~~~~

.. code-block:: ipython3

   # Access beads
   beads = itp.beads #.copy()  # Returns a list of TopAtom objects representing beads

   # Access bonds
   bonds = itp.bonds #.copy()  # Returns a list of TopIndices objects representing bonds

   # Access angles
   angles = itp.angles #.copy()  # Returns a list of TopIndices objects representing angles

   # Access dihedrals
   dihedrals = itp.dihedrals #.copy()  # Returns a list of TopIndices objects representing dihedrals

   # Access impropers
   impropers = itp.impropers #.copy()  # Returns a list of TopIndices objects representing impropers

   # Add a new bead
   new_atom = {
       "name": "B1",
       "type": "B",
       "charge": 0,
       "mass": 12,
       "residue": {"name": "ALA", "indx": 1},
       "group": -1
   }
   itp.atoms.append(TopAtom(**new_atom))
   print(beads,"\n")
   print(itp.beads, "\n")

   # Modify an existing bead
   itp.beads[-1]["charge"] = -0.5  # Update the charge of the first bead
   itp.beads[-2].charge = 0.5  # Update the charge of the first bead

   # Add a new bond
   new_bond = {
       "name": "A4-B1",
       "type": "A-B",
       "indx": [3,4],
       "func": 1,         # Bond function index 
       "fprm": (15, 100)  # Bond function parameters
   }
   #itp.bonds.append(TopIndices.from_dict(new_bond))
   itp.bonds.append(TopIndices(**new_bond))
   #bonds[-1]['name']="A4-B1"
   bonds[-1].name="A4-B1"
   print(bonds)
   print(itp.bonds)

   #itp.beads[0]["charge"] = 0.5  # Update the charge of the first bead

   #Save the modified topology to a file
   itp.write()
   #print(Path('out/demo.itp').read_text())
   print(Path('out/converted.itp').read_text())

.. code-block:: text

   [TopAtom(name='A1', type='A', mass=12.0, charge=0.5, group=1, residue={'name': 'MOL', 'indx': 1}, segment='MAIN'), TopAtom(name='A2', type='A', mass=12.0, charge=-0.5, group=2, residue={'name': 'MOL', 'indx': 1}, segment='MAIN'), TopAtom(name='A3', type='A', mass=12.0, charge=0.3, group=3, residue={'name': 'MOL', 'indx': 1}, segment='MAIN'), TopAtom(name='A4', type='A', mass=12.0, charge=-0.3, group=4, residue={'name': 'MOL', 'indx': 1}, segment='MAIN'), TopAtom(name='B1', type='B', mass=12.0, charge=0.0, group=-1, residue={'name': 'ALA', 'indx': 1}, segment='')] 

   [TopAtom(name='A1', type='A', mass=12.0, charge=0.5, group=1, residue={'name': 'MOL', 'indx': 1}, segment='MAIN'), TopAtom(name='A2', type='A', mass=12.0, charge=-0.5, group=2, residue={'name': 'MOL', 'indx': 1}, segment='MAIN'), TopAtom(name='A3', type='A', mass=12.0, charge=0.3, group=3, residue={'name': 'MOL', 'indx': 1}, segment='MAIN'), TopAtom(name='A4', type='A', mass=12.0, charge=-0.3, group=4, residue={'name': 'MOL', 'indx': 1}, segment='MAIN'), TopAtom(name='B1', type='B', mass=12.0, charge=0.0, group=-1, residue={'name': 'ALA', 'indx': 1}, segment='')] 

   [TopIndices(indx=(0, 1), func=-1, fprm='None', name='A1-A2', type='A-A'), TopIndices(indx=(1, 2), func=-1, fprm='None', name='A2-A3', type='A-A'), TopIndices(indx=(2, 3), func=-1, fprm='None', name='A3-A4', type='A-A'), TopIndices(indx=(3, 4), func=1, fprm=(15.0, 100.0), name='A4-B1', type='A-B')]
   [TopIndices(indx=(0, 1), func=-1, fprm='None', name='A1-A2', type='A-A'), TopIndices(indx=(1, 2), func=-1, fprm='None', name='A2-A3', type='A-A'), TopIndices(indx=(2, 3), func=-1, fprm='None', name='A3-A4', type='A-A'), TopIndices(indx=(3, 4), func=1, fprm=(15.0, 100.0), name='A4-B1', type='A-B')]
   ; Generated by Shapespyer

   [ moleculetype ]
   ; name    nrexcl
   MOL        3

   [ atoms ]
   ;  id     type resid/name aname cgnr charge mass
       1        A    1 MOL  A1       1    0.50000     12.0
       2        A    1 MOL  A2       2   -0.50000     12.0
       3        A    1 MOL  A3       3    0.30000     12.0
       4        A    1 MOL  A4       4    0.50000     12.0
       5        B    1 ALA  B1       5   -0.50000     12.0

   [ bonds ]
   ;   ai     aj  func    params
        1      2  -1 
        2      3  -1 
        3      4  -1 
        4      5   1    15.0000  100.0000

   [ angles ]
   ;   ai     aj     ak  func    params
        1      2      3  -1 
        2      3      4  -1 

   [ dihedrals ]
   ; proper dihedrals
   ;   ai     aj     ak     al  func    params
        1      2      3      4  -1 

   [ dihedrals ]
   ; improper dihedrals
   ;   ai     aj     ak     al  func    params
        2      1      4      3  -1 

Accessing Topology Data
~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: ipython3

   # Accessing detailed information

   print(f"{itp.parameters}")

   print("\nBeads:")
   for bead in itp.beads:
       print(bead)

   print("\nAtoms:")
   for atom in itp.atoms:
       print(atom)

   print("\nBonds:")
   for bond in itp.bonds:
       print(bond)

   print("\nAngles:")
   for angle in itp.angles:
       print(angle)

.. code-block:: text

   TopologyParameters::
     remarks = [
       'REMARKS TEST PSF FILE'
     ]
     atoms = [
       TopAtom(name='A1', type='A', mass=12.0, charge=0.5, group=1, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
       TopAtom(name='A2', type='A', mass=12.0, charge=-0.5, group=2, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
       TopAtom(name='A3', type='A', mass=12.0, charge=0.3, group=3, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
       TopAtom(name='A4', type='A', mass=12.0, charge=0.5, group=4, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
       TopAtom(name='B1', type='B', mass=12.0, charge=-0.5, group=-1, residue={'name': 'ALA', 'indx': 1}, segment='')
     ]
     bonds = [
       TopIndices(indx=(0, 1), func=-1, fprm='None', name='A1-A2', type='A-A')
       TopIndices(indx=(1, 2), func=-1, fprm='None', name='A2-A3', type='A-A')
       TopIndices(indx=(2, 3), func=-1, fprm='None', name='A3-A4', type='A-A')
       TopIndices(indx=(3, 4), func=1, fprm=(15.0, 100.0), name='A4-B1', type='A-B')
     ]
     angles = [
       TopIndices(indx=(0, 1, 2), func=-1, fprm='None', name='A1-A2-A3', type='A-A-A')
       TopIndices(indx=(1, 2, 3), func=-1, fprm='None', name='A2-A3-A4', type='A-A-A')
     ]
     dihedrals = [
       TopIndices(indx=(0, 1, 2, 3), func=-1, fprm='None', name='A1-A2-A3-A4', type='A-A-A-A')
     ]
     impropers = [
       TopIndices(indx=(1, 0, 3, 2), func=-1, fprm='None', name='A2-A1-A4-A3', type='A-A-A-A')
     ]

   Beads:
   TopAtom(name='A1', type='A', mass=12.0, charge=0.5, group=1, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
   TopAtom(name='A2', type='A', mass=12.0, charge=-0.5, group=2, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
   TopAtom(name='A3', type='A', mass=12.0, charge=0.3, group=3, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
   TopAtom(name='A4', type='A', mass=12.0, charge=0.5, group=4, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
   TopAtom(name='B1', type='B', mass=12.0, charge=-0.5, group=-1, residue={'name': 'ALA', 'indx': 1}, segment='')

   Atoms:
   TopAtom(name='A1', type='A', mass=12.0, charge=0.5, group=1, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
   TopAtom(name='A2', type='A', mass=12.0, charge=-0.5, group=2, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
   TopAtom(name='A3', type='A', mass=12.0, charge=0.3, group=3, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
   TopAtom(name='A4', type='A', mass=12.0, charge=0.5, group=4, residue={'name': 'MOL', 'indx': 1}, segment='MAIN')
   TopAtom(name='B1', type='B', mass=12.0, charge=-0.5, group=-1, residue={'name': 'ALA', 'indx': 1}, segment='')

   Bonds:
   TopIndices(indx=(0, 1), func=-1, fprm='None', name='A1-A2', type='A-A')
   TopIndices(indx=(1, 2), func=-1, fprm='None', name='A2-A3', type='A-A')
   TopIndices(indx=(2, 3), func=-1, fprm='None', name='A3-A4', type='A-A')
   TopIndices(indx=(3, 4), func=1, fprm=(15.0, 100.0), name='A4-B1', type='A-B')

   Angles:
   TopIndices(indx=(0, 1, 2), func=-1, fprm='None', name='A1-A2-A3', type='A-A-A')
   TopIndices(indx=(1, 2, 3), func=-1, fprm='None', name='A2-A3-A4', type='A-A-A')
