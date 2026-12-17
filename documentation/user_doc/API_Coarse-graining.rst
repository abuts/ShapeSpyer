Shapespyer APIs for coarse-graining workflows
=============================================

Follow the Shapespyer installation instructions: `https://simnavi.gitlab.io/shapespyer.io/installation.html <https://simnavi.gitlab.io/shapespyer.io/installation.html>`__

Coarse-graining
---------------

The method of **coarse-graining** (CG) allows for simplifying a detailed (usually all-atom, AA) representation of a molecular system by grouping several interconnected (or spacially close to each other) atoms into larger *particles*, so-called **CG beads**, as illustrated below in the case of SDS surfactant.

.. image:: images/SDS_AA-CG_single_315x350.png
   :alt: image.png

The coarse-graining functionality is implemented within the ``shapes.cgmap`` subpackage (see above for the relevant imports).

**The Coarse-Graining workflow and relevant classes / objects:**

1. **AA-CG mapping file** is required. Typically, the coarse-graining procedure is seeded with a Martini style (ASCII/text) ``.map`` file containing a formal prescription for grouping atoms to form CG beads, where an atom can possibly contribute to more than one bead. Upon processing a ``.map`` file for the first time, the mapping details are stored in either JSON or YAML files, which are more convenient to deal with from within a Python workflow.

2. ``shapes.cgmap.martini_converter.MartiniMapConverter``: This class converts Martini ``.map`` files (ASCII/ text) to internal Python-dictionary representation which is then stored in either JSON or YAML file(s). The mapping data can, optionally, also include CG molecule topology data, i.e. beads' attributes, definitions of bonds and angles, read in from ``.itp`` file, if present (can be found in the online Martini repository).

   When initialising ``MartiniMapConverter`` object from a Martini style ``.map`` file, one can also provide an accompanying topology file in the Gromacs ``.itp`` format (only supported for now). This way the definitions from ``[atoms]``, ``[bonds]`` and ``[angles]`` sections in the ``.itp`` file can be added to the resulting JSON/YAML file(s).

   Later, JSON or YAML formatted AA-CG maps can be read in directly, skipping the initial conversion step.

3. ``shapes.cgmap.molecule_mapper.MoleculeMapper``: An instance (object) of this class is created based on the input from a JSON or YAML formatted mapping file, inclduing information about the 'atomic content' of the beads but also ``bonds`` and ``angles`` parameterisation if topology details have also been added.

4. ``shapes.cgamp.coarse_grainer.CoarseGrainer``: This class performs the coarse-graining process. It uses the AA-CG mapping prescription contained in a ``MoleculeMapper`` object to coarse-grain either a single molecular configuration or an entire set of these stored in a ``.dcd`` trajectory file.

5. **Coarse-Graining:** The process iterates through each molecule in the structure:

   - For each residue in the molecule, the corresponding beads are retrieved using the ``MoleculeMapper``. *Only molecules defined in the mapping will be coarse-grained. Any other will be ignored and not included.*

   - The position of each bead is calculated based on the positions of the atoms it represents (as defined in the mapping).

   - Properties (e.g., charge, mass) of each bead are set based on the mapping.

   - Output: Once all molecules have been coarse-grained, the resulting coarse-grained structure is written to an output file. The output format will be the same as the input.

**Diagram of the CG Workflow:**

.. image:: images/cg.png
   :alt: image

The imports needed for the code below to work:

.. code-block:: ipython3

   from shapes.ioports.iotop import ITPTopology, Topology, PSFTopology
   from shapes.ioports.iotraj import DCDTrajectory
   from shapes.ioports.ioframe import DCDFrame
   from shapes.ioports.iogro import groFile

   from shapes.cgmap.coarse_grainer import CoarseGrainer
   from shapes.cgmap.martini_converter import MartiniMapConverter
   from shapes.cgmap.molecule_mapper import MoleculeMapper
   from pathlib import Path

   import json
   from pprint import pprint

Variable definitions used below:

.. code-block:: ipython3

   dcd_file = "sds_and_water.dcd"
   gro_file = "sds_and_water.gro"
   pdb_file = "sds_and_water.pdb"
   itp_file = "SDS-charm36-martini.itp"
   map_file = "SDS-charm36-martini.map"
   output_dir = Path('out/')
   input_dir = Path('inp/')

Converting .map to a MoleculeMapper object
------------------------------------------

Internally within Shapespyer, a ``MoleculeMapper`` object is required to handle the mapping data that describes the transformation from atomistic to coarse-grain represention.

The ``MoleculeMapper`` object works with either JSON or YAML formatted files.

A class has been created to convert a map file to this structure. Additionally, a Topology object based on the IOTopology class can be provided to add more information to the dictionary map which is read by the MoleculeMapper class.

The parse_map_file() method of the MartiniMappingConverter class parses the .map file and extracts the relevant information. The to_dict() method converts the parsed data to a Python dictionary structure.

.. code-block:: ipython3

   converter = MartiniMapConverter()
   with open(input_dir.joinpath(map_file), "r") as f:
       map_content = f.read()
   converter.parse_map_str(map_content)

   #print(f"Topology = {converter.topology}")

   dict_data = converter.to_dict()

   pprint(dict_data)

   mapper = MoleculeMapper(dict_data)

.. code-block:: text

   {'SDS': {'angles': [],
            'beads': [{'atoms': ['S', 'OS1', 'OS2', 'OS3', 'OS4'],
                       'charge': 0.0,
                       'mass': 0.0,
                       'name': 'SO4',
                       'residue': 'SDS',
                       'type': '',
                       'weights': [1.0, 1.0, 1.0, 1.0, 1.0]},
                      {'atoms': ['C1',
                                 'H11',
                                 'H12',
                                 'C2',
                                 'H21',
                                 'H22',
                                 'C3',
                                 'H31',
                                 'H32',
                                 'C4',
                                 'H41',
                                 'H42'],
                       'charge': 0.0,
                       'mass': 0.0,
                       'name': 'C1',
                       'residue': 'SDS',
                       'type': '',
                       'weights': [1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0]},
                      {'atoms': ['C5',
                                 'H51',
                                 'H52',
                                 'C6',
                                 'H61',
                                 'H62',
                                 'C7',
                                 'H71',
                                 'H72',
                                 'C8',
                                 'H81',
                                 'H82'],
                       'charge': 0.0,
                       'mass': 0.0,
                       'name': 'C2',
                       'residue': 'SDS',
                       'type': '',
                       'weights': [1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0]},
                      {'atoms': ['C9',
                                 'H91',
                                 'H92',
                                 'C10',
                                 'H101',
                                 'H102',
                                 'C11',
                                 'H111',
                                 'H112',
                                 'C12',
                                 'H121',
                                 'H122',
                                 'H123'],
                       'charge': 0.0,
                       'mass': 0.0,
                       'name': 'C3',
                       'residue': 'SDS',
                       'type': '',
                       'weights': [1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0]}],
            'bonds': [],
            'residue': 'SDS'}}

**Explanation of output:**

The output above shows the dictionary data generated by the ``MartiniMapConverter`` after parsing the ``.map`` file. This ``dict_data`` represents the mapping rules for the 'SDS' residue. Let's break down the structure:

- The top-level key ``'SDS'`` indicates that this mapping is for the residue named 'SDS'.

- Inside the 'SDS' mapping, you find:

  - ``'residue': 'SDS'``: Confirms the residue name.

  - ``'beads'``: This is a list of bead definitions for the 'SDS' residue. Each dictionary in this list defines a single bead type. For example, the first bead definition is: {'atoms': ['S', 'OS1', 'OS2', 'OS3', 'OS4'],  'charge': 0.0,  'mass': 0.0,  'name': 'SO4',  'residue': 'SDS',  'type': '',  'weights': [1.0, 1.0, 1.0, 1.0, 1.0]}

    This defines a bead named 'SO4' for the 'SDS' residue. The ``'atoms'`` list specifies which atoms from the full atomistic structure will be grouped into this bead (Sulfur 'S' and oxygens 'OS1', 'OS2', 'OS3', 'OS4'). The ``'weights'`` list (currently all 1.0s) indicates how the positions of these atoms will contribute to the bead's position. The ``'charge'``, ``'mass'``, and ``'type'`` fields are currently empty or zero because we have only read in the ``.map`` file so far.

  - ``'bonds': []``: This list is empty because bond information is not contained in the ``.map`` file.

  - ``'angles': []``: Similarly, this list is empty as angle information is not present in the ``.map`` file.

This dictionary output is the Python 'raw' representation of the data extracted from the ``.map`` file and will be used to create the ``MoleculeMapper`` object from a JSON file in the next steps.

Converting .map and .itp to a MoleculeMapper object
---------------------------------------------------

By providing a ``Topology`` object to the ``update_from_itp()`` method of ``MartiniMapConverter`` (instantiated as ``converter`` object), the otherwise empty fields, such as ``bonds`` and ``angles``, in the ``dict_data`` will be populated with these details.

.. code-block:: ipython3

   converter = MartiniMapConverter()
   with open(input_dir.joinpath(map_file), "r") as f:
       map_content = f.read()
   converter.parse_map_str(map_content)

   itp_topology = ITPTopology.from_file(input_dir.joinpath(itp_file))
   converter.update_from_itp(itp_topology)

   dict_data = converter.to_dict()

   pprint(dict_data)
   mapper = MoleculeMapper(dict_data)

.. code-block:: text

   {'SDS': {'angles': [{'fprm': (180.0, 25.0),
                        'func': 2,
                        'indx': (0, 1, 2),
                        'name': 'SO4-C1-C2',
                        'type': 'SO4-C1-C2'},
                       {'fprm': (180.0, 35.0),
                        'func': 2,
                        'indx': (1, 2, 3),
                        'name': 'C1-C2-C3',
                        'type': 'C1-C2-C3'}],
            'beads': [{'atoms': ['S', 'OS1', 'OS2', 'OS3', 'OS4'],
                       'charge': -1.0,
                       'mass': 32.06,
                       'name': 'SO4',
                       'residue': 'SDS',
                       'type': 'SO4',
                       'weights': [1.0, 1.0, 1.0, 1.0, 1.0]},
                      {'atoms': ['C1',
                                 'H11',
                                 'H12',
                                 'C2',
                                 'H21',
                                 'H22',
                                 'C3',
                                 'H31',
                                 'H32',
                                 'C4',
                                 'H41',
                                 'H42'],
                       'charge': 0.0,
                       'mass': 15.9994,
                       'name': 'C1',
                       'residue': 'SDS',
                       'type': 'C1',
                       'weights': [1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0]},
                      {'atoms': ['C5',
                                 'H51',
                                 'H52',
                                 'C6',
                                 'H61',
                                 'H62',
                                 'C7',
                                 'H71',
                                 'H72',
                                 'C8',
                                 'H81',
                                 'H82'],
                       'charge': 0.0,
                       'mass': 15.9994,
                       'name': 'C2',
                       'residue': 'SDS',
                       'type': 'C2',
                       'weights': [1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0]},
                      {'atoms': ['C9',
                                 'H91',
                                 'H92',
                                 'C10',
                                 'H101',
                                 'H102',
                                 'C11',
                                 'H111',
                                 'H112',
                                 'C12',
                                 'H121',
                                 'H122',
                                 'H123'],
                       'charge': 0.0,
                       'mass': 15.9994,
                       'name': 'C3',
                       'residue': 'SDS',
                       'type': 'C3',
                       'weights': [1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0,
                                   1.0]}],
            'bonds': [{'fprm': (0.45, 1250.0),
                       'func': 1,
                       'indx': (0, 1),
                       'name': 'SO4-C1',
                       'type': 'SO4-C1'},
                      {'fprm': (0.48, 1250.0),
                       'func': 1,
                       'indx': (1, 2),
                       'name': 'C1-C2',
                       'type': 'C1-C2'},
                      {'fprm': (0.48, 1250.0),
                       'func': 1,
                       'indx': (2, 3),
                       'name': 'C2-C3',
                       'type': 'C2-C3'}],
            'residue': 'SDS'}}

**Explanation of output:**

One can see that the ``dict_data`` for the 'SDS' residue now contains significantly more information compared to the previous output. This is because we have now used the ``update_from_itp()`` method to incorporate data from the ``.itp`` topology file. The key additions are:

- ``'beads'`` section is enriched:

  - ``'charge'``: The beads now have charge values assigned (e.g., ``'SO4': -1.0``, ``'C1': 0.0``).

  - ``'mass'``: Masses are now defined for each bead type (e.g., ``'SO4': 32.06``, ``'C1': 15.9994``).

  - ``'type'``: Bead types are specified (e.g., ``'SO4': 'SO4'``, ``'C1': 'C1'``).

- ``'bonds'`` section is populated: This section now contains a list of bond definitions for the SDS residue. Each bond entry includes:

  - ``'name'``: A descriptive name for the bond (e.g., ``'SO4-C1'``).

  - ``'type'``: A bond type identifier (e.g., ``'SO4-C1'``).

  - ``'indx'``: A tuple ``(0, 1)`` indicating that this bond is between bead index 0 and bead index 1 (within the 'beads' list for the 'SDS' residue).

  - ``'func'``: Functional form of the interaction potential for the bond (e.g. ``1`` for 'harmonic spring').

  - ``'fprm'``: Force field parameters for the bond (e.g., ``[0.45, 1250.0]``).

- ``'angles'`` section is populated: This section is similar to ``'bonds'`` and now defines angles within the SDS residue:

  - ``'name'``: Angle name (e.g., ``'SO4-C1-C2'``).

  - ``'type'``: Angle type (e.g., ``'SO4-C1-C2'``).

  - ``'indx'``: A tuple ``(0, 1, 2)`` indicating the beads forming the angle (bead indices 0, 1, and 2).

  - ``'func'``: Functional form of the interaction potential for the angle (e.g. ``2`` for 'harmonic cosine').

  - ``'fprm'``: Force field parameters for the angle (e.g., ``[180.0, 25.0]``).

Combining multiple .map / .itp files
------------------------------------

To combine multiple mapping files to a single JSON file, one can use more than one dictionary as illustrated below. For example, when working with a system containing different types of molecules, it is convenient to have mapping and topology files corresponding to each particular molecule. Combining them allows us to create a single MoleculeMapper for the entire system, which once created can be reused.

.. code-block:: ipython3

   SDS_itp = "SDS-charm36-martini.itp"
   SDS_map = "SDS-charm36-martini.map"

   POPC_itp = "martini_v2.0_POPC_02.itp"
   POPC_map = "POPC-charmm36.map"

   converter = MartiniMapConverter()
   with open(input_dir.joinpath(SDS_map), "r") as f:
       map_content = f.read()
   converter.parse_map_str(map_content)

   itp_topology = ITPTopology.from_file(input_dir.joinpath(SDS_itp))
   converter.update_from_itp(itp_topology)

   dict1 = converter.to_dict()

   converter = MartiniMapConverter()
   with open(input_dir.joinpath(POPC_map), "r") as f:  
       map_content = f.read()
   converter.parse_map_str(map_content)

   itp_topology = ITPTopology.from_file(input_dir.joinpath(POPC_itp))
   converter.update_from_itp(itp_topology)

   dict2 = converter.to_dict()
   dict_data = {**dict1, **dict2}

   mapper = MoleculeMapper(dict_data)

Once a MoleculeMapper is created, you can query it to get information about the mapping. For example, to see which residues are defined in the mapping, you can use the get_all_residues() method:

.. code-block:: ipython3

   residues = mapper.get_all_residues()
   print(residues)

.. code-block:: text

   ['SDS', 'POPC']

To find out what names and (unique) types of coarse-grained beads are defined for a specific residue, you can use the get_bead_types() method. This is useful to understand the coarse-grained representation of each residue:

.. code-block:: ipython3

   for res in residues:
       beads = mapper.get_bead_names(res)
       print(f"{res}: {beads}")

   for res in residues:
       beads = mapper.get_bead_types(res)
       print(f"{res}: {beads}")

.. code-block:: text

   SDS: ('SO4', 'C3', 'C2', 'C1')
   POPC: ('PO4', 'C2B', 'GL1', 'C3B', 'C3A', 'GL2', 'C1A', 'D2A', 'C1B', 'C4B', 'C4A', 'NC3')
   SDS: {'SO4', 'C3', 'C2', 'C1'}
   POPC: {'Q0', 'C3', 'Na', 'C1', 'Qa'}

Get all of the atoms + info for a residue in a mapping
------------------------------------------------------

For detailed information about the beads of a specific residue, including the atoms they represent, their charges, masses, etc., you can use the get_beads_for_residue() method. This provides a complete view of the bead definitions for a given residue.

.. code-block:: ipython3

   for res in residues:
       beads = mapper.get_beads_for_residue(res)
       pprint(beads)
       for ib, bead in enumerate(beads):
           print(f"Bead {bead['name']}: {bead['atoms']}\n")

.. code-block:: text

   [{'atoms': ['S', 'OS1', 'OS2', 'OS3', 'OS4'],
     'charge': -1.0,
     'mass': 32.06,
     'name': 'SO4',
     'residue': 'SDS',
     'type': 'SO4',
     'weights': [1.0, 1.0, 1.0, 1.0, 1.0]},
    {'atoms': ['C1',
               'H11',
               'H12',
               'C2',
               'H21',
               'H22',
               'C3',
               'H31',
               'H32',
               'C4',
               'H41',
               'H42'],
     'charge': 0.0,
     'mass': 15.9994,
     'name': 'C1',
     'residue': 'SDS',
     'type': 'C1',
     'weights': [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]},
    {'atoms': ['C5',
               'H51',
               'H52',
               'C6',
               'H61',
               'H62',
               'C7',
               'H71',
               'H72',
               'C8',
               'H81',
               'H82'],
     'charge': 0.0,
     'mass': 15.9994,
     'name': 'C2',
     'residue': 'SDS',
     'type': 'C2',
     'weights': [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]},
    {'atoms': ['C9',
               'H91',
               'H92',
               'C10',
               'H101',
               'H102',
               'C11',
               'H111',
               'H112',
               'C12',
               'H121',
               'H122',
               'H123'],
     'charge': 0.0,
     'mass': 15.9994,
     'name': 'C3',
     'residue': 'SDS',
     'type': 'C3',
     'weights': [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]}]
   Bead SO4: ['S', 'OS1', 'OS2', 'OS3', 'OS4']

   Bead C1: ['C1', 'H11', 'H12', 'C2', 'H21', 'H22', 'C3', 'H31', 'H32', 'C4', 'H41', 'H42']

   Bead C2: ['C5', 'H51', 'H52', 'C6', 'H61', 'H62', 'C7', 'H71', 'H72', 'C8', 'H81', 'H82']

   Bead C3: ['C9', 'H91', 'H92', 'C10', 'H101', 'H102', 'C11', 'H111', 'H112', 'C12', 'H121', 'H122', 'H123']

   [{'atoms': ['N',
               'C12',
               'C13',
               'C14',
               'C15',
               'H12A',
               'H12B',
               'H13A',
               'H13B',
               'H13C',
               'H14A',
               'H14B',
               'H14C',
               'H15A',
               'H15B',
               'H15C',
               'C11',
               'H11A',
               'H11B',
               'O12'],
     'charge': 1.0,
     'mass': 1.0,
     'name': 'NC3',
     'residue': 'POPC',
     'type': 'Q0',
     'weights': [1.0,
                 0.75,
                 1.0,
                 1.0,
                 1.0,
                 0.75,
                 0.75,
                 1.0,
                 1.0,
                 1.0,
                 1.0,
                 1.0,
                 1.0,
                 1.0,
                 1.0,
                 1.0,
                 0.5,
                 0.5,
                 0.5,
                 0.25]},
    {'atoms': ['C12',
               'H12A',
               'H12B',
               'C11',
               'H11A',
               'H11B',
               'P',
               'O13',
               'O14',
               'O12',
               'O11',
               'C1',
               'HA',
               'HB',
               'C3',
               'HX',
               'HY'],
     'charge': -1.0,
     'mass': 1.0,
     'name': 'PO4',
     'residue': 'POPC',
     'type': 'Qa',
     'weights': [0.25,
                 0.25,
                 0.25,
                 0.5,
                 0.5,
                 0.5,
                 1.0,
                 1.0,
                 1.0,
                 0.75,
                 0.6666666666666666,
                 0.3333333333333333,
                 0.3333333333333333,
                 0.3333333333333333,
                 0.25,
                 0.25,
                 0.25]},
    {'atoms': ['O11',
               'C1',
               'HA',
               'HB',
               'C2',
               'HS',
               'O21',
               'C21',
               'O22',
               'C22',
               'H2R',
               'H2S',
               'C31'],
     'charge': 0.0,
     'mass': 1.0,
     'name': 'GL1',
     'residue': 'POPC',
     'type': 'Na',
     'weights': [0.3333333333333333,
                 0.6666666666666666,
                 0.6666666666666666,
                 0.6666666666666666,
                 0.6666666666666666,
                 0.6666666666666666,
                 0.5,
                 0.5,
                 1.0,
                 0.3333333333333333,
                 0.3333333333333333,
                 0.3333333333333333,
                 0.3333333333333333]},
    {'atoms': ['C2',
               'HS',
               'O21',
               'C3',
               'HX',
               'HY',
               'O31',
               'C31',
               'O32',
               'C32',
               'H2X',
               'H2Y'],
     'charge': 0.0,
     'mass': 1.0,
     'name': 'GL2',
     'residue': 'POPC',
     'type': 'Na',
     'weights': [0.3333333333333333,
                 0.3333333333333333,
                 0.25,
                 0.75,
                 0.75,
                 0.75,
                 1.0,
                 0.3333333333333333,
                 1.0,
                 0.3333333333333333,
                 0.3333333333333333,
                 0.3333333333333333]},
    {'atoms': ['O21', 'C21', 'C22', 'H2R', 'H2S', 'C23', 'C24', 'C25', 'C26'],
     'charge': 0.0,
     'mass': 1.0,
     'name': 'C1A',
     'residue': 'POPC',
     'type': 'C1',
     'weights': [0.25,
                 0.5,
                 0.6666666666666666,
                 0.6666666666666666,
                 0.6666666666666666,
                 1.0,
                 0.75,
                 0.5,
                 0.25]},
    {'atoms': ['C24',
               'C25',
               'C26',
               'C27',
               'C28',
               'C29',
               'H91',
               'C210',
               'H101',
               'C211'],
     'charge': 0.0,
     'mass': 1.0,
     'name': 'D2A',
     'residue': 'POPC',
     'type': 'C3',
     'weights': [0.25,
                 0.5,
                 0.75,
                 1.0,
                 0.75,
                 0.6666666666666666,
                 0.5,
                 0.3333333333333333,
                 0.5,
                 0.25]},
    {'atoms': ['C28',
               'C29',
               'H91',
               'C210',
               'H101',
               'C211',
               'C212',
               'C213',
               'C214',
               'C215'],
     'charge': 0.0,
     'mass': 1.0,
     'name': 'C3A',
     'residue': 'POPC',
     'type': 'C1',
     'weights': [0.25,
                 0.3333333333333333,
                 0.5,
                 0.6666666666666666,
                 0.5,
                 0.75,
                 1.0,
                 0.75,
                 0.5,
                 0.25]},
    {'atoms': ['C213', 'C214', 'C215', 'C216', 'C217', 'C218'],
     'charge': 0.0,
     'mass': 1.0,
     'name': 'C4A',
     'residue': 'POPC',
     'type': 'C1',
     'weights': [0.25, 0.5, 0.75, 1.0, 1.0, 1.0]},
    {'atoms': ['C31',
               'C32',
               'H2X',
               'H2Y',
               'C33',
               'H3X',
               'H3Y',
               'C34',
               'H4X',
               'H4Y',
               'C35',
               'H5X',
               'H5Y',
               'C36',
               'H6X',
               'H6Y'],
     'charge': 0.0,
     'mass': 1.0,
     'name': 'C1B',
     'residue': 'POPC',
     'type': 'C1',
     'weights': [0.3333333333333333,
                 0.6666666666666666,
                 0.6666666666666666,
                 0.6666666666666666,
                 1.0,
                 1.0,
                 1.0,
                 0.6666666666666666,
                 0.6666666666666666,
                 0.6666666666666666,
                 0.5,
                 0.5,
                 0.5,
                 0.3333333333333333,
                 0.3333333333333333,
                 0.3333333333333333]},
    {'atoms': ['C34',
               'H4X',
               'H4Y',
               'C35',
               'H5X',
               'H5Y',
               'C36',
               'H6X',
               'H6Y',
               'C37',
               'H7X',
               'H7Y',
               'C38',
               'H8X',
               'H8Y',
               'C39',
               'H9X',
               'H9Y',
               'C310',
               'H10X',
               'H10Y',
               'C311',
               'H11X',
               'H11Y'],
     'charge': 0.0,
     'mass': 1.0,
     'name': 'C2B',
     'residue': 'POPC',
     'type': 'C1',
     'weights': [0.3333333333333333,
                 0.3333333333333333,
                 0.3333333333333333,
                 0.5,
                 0.5,
                 0.5,
                 0.6666666666666666,
                 0.6666666666666666,
                 0.6666666666666666,
                 1.0,
                 1.0,
                 1.0,
                 0.75,
                 0.75,
                 0.75,
                 0.6666666666666666,
                 0.6666666666666666,
                 0.6666666666666666,
                 0.5,
                 0.5,
                 0.5,
                 0.3333333333333333,
                 0.3333333333333333,
                 0.3333333333333333]},
    {'atoms': ['C38',
               'H8X',
               'H8Y',
               'C39',
               'H9X',
               'H9Y',
               'C310',
               'H10X',
               'H10Y',
               'C311',
               'H11X',
               'H11Y',
               'C312',
               'H12X',
               'H12Y',
               'C313',
               'H13X',
               'H13Y',
               'C314',
               'H14X',
               'H14Y',
               'C315',
               'H15X',
               'H15Y'],
     'charge': 0.0,
     'mass': 1.0,
     'name': 'C3B',
     'residue': 'POPC',
     'type': 'C1',
     'weights': [0.25,
                 0.25,
                 0.25,
                 0.3333333333333333,
                 0.3333333333333333,
                 0.3333333333333333,
                 0.5,
                 0.5,
                 0.5,
                 0.6666666666666666,
                 0.6666666666666666,
                 0.6666666666666666,
                 1.0,
                 1.0,
                 1.0,
                 0.6666666666666666,
                 0.6666666666666666,
                 0.6666666666666666,
                 0.5,
                 0.5,
                 0.5,
                 0.3333333333333333,
                 0.3333333333333333,
                 0.3333333333333333]},
    {'atoms': ['C313',
               'H13X',
               'H13Y',
               'C314',
               'H14X',
               'H14Y',
               'C315',
               'H15X',
               'H15Y',
               'C316',
               'H16X',
               'H16Y',
               'H16Z'],
     'charge': 0.0,
     'mass': 1.0,
     'name': 'C4B',
     'residue': 'POPC',
     'type': 'C1',
     'weights': [0.3333333333333333,
                 0.3333333333333333,
                 0.3333333333333333,
                 0.5,
                 0.5,
                 0.5,
                 0.6666666666666666,
                 0.6666666666666666,
                 0.6666666666666666,
                 1.0,
                 1.0,
                 1.0,
                 1.0]}]
   Bead NC3: ['N', 'C12', 'C13', 'C14', 'C15', 'H12A', 'H12B', 'H13A', 'H13B', 'H13C', 'H14A', 'H14B', 'H14C', 'H15A', 'H15B', 'H15C', 'C11', 'H11A', 'H11B', 'O12']

   Bead PO4: ['C12', 'H12A', 'H12B', 'C11', 'H11A', 'H11B', 'P', 'O13', 'O14', 'O12', 'O11', 'C1', 'HA', 'HB', 'C3', 'HX', 'HY']

   Bead GL1: ['O11', 'C1', 'HA', 'HB', 'C2', 'HS', 'O21', 'C21', 'O22', 'C22', 'H2R', 'H2S', 'C31']

   Bead GL2: ['C2', 'HS', 'O21', 'C3', 'HX', 'HY', 'O31', 'C31', 'O32', 'C32', 'H2X', 'H2Y']

   Bead C1A: ['O21', 'C21', 'C22', 'H2R', 'H2S', 'C23', 'C24', 'C25', 'C26']

   Bead D2A: ['C24', 'C25', 'C26', 'C27', 'C28', 'C29', 'H91', 'C210', 'H101', 'C211']

   Bead C3A: ['C28', 'C29', 'H91', 'C210', 'H101', 'C211', 'C212', 'C213', 'C214', 'C215']

   Bead C4A: ['C213', 'C214', 'C215', 'C216', 'C217', 'C218']

   Bead C1B: ['C31', 'C32', 'H2X', 'H2Y', 'C33', 'H3X', 'H3Y', 'C34', 'H4X', 'H4Y', 'C35', 'H5X', 'H5Y', 'C36', 'H6X', 'H6Y']

   Bead C2B: ['C34', 'H4X', 'H4Y', 'C35', 'H5X', 'H5Y', 'C36', 'H6X', 'H6Y', 'C37', 'H7X', 'H7Y', 'C38', 'H8X', 'H8Y', 'C39', 'H9X', 'H9Y', 'C310', 'H10X', 'H10Y', 'C311', 'H11X', 'H11Y']

   Bead C3B: ['C38', 'H8X', 'H8Y', 'C39', 'H9X', 'H9Y', 'C310', 'H10X', 'H10Y', 'C311', 'H11X', 'H11Y', 'C312', 'H12X', 'H12Y', 'C313', 'H13X', 'H13Y', 'C314', 'H14X', 'H14Y', 'C315', 'H15X', 'H15Y']

   Bead C4B: ['C313', 'H13X', 'H13Y', 'C314', 'H14X', 'H14Y', 'C315', 'H15X', 'H15Y', 'C316', 'H16X', 'H16Y', 'H16Z']

Performing Coarse-Graining
--------------------------

Initializing CoarseGrainer
--------------------------

The ``CoarseGrainer`` class can be initialised in several ways, depending on how you want to provide the mapping information.

.. code-block:: ipython3

   # Call with JSON object (Useful if multiple mappings are used)
   mapper.save_to_file("out/mapping.json")

   cg = CoarseGrainer(str("out/mapping.json"))

   # Call with a single map file
   cg = CoarseGrainer(str(input_dir.joinpath(map_file)))

   #print(f"{input_dir.joinpath(map_file)}  &  {input_dir.joinpath(itp_file)}")

   # Call with a .map and .itp file
   cg = CoarseGrainer(str(input_dir.joinpath(map_file)), str(input_dir.joinpath(itp_file)))

Performing Coarse-Graining
--------------------------

Once the ``CoarseGrainer`` object is initialised with the mapping information, you can use it to coarse-grain molecular structures and trajectories.

Coarse Graining a single configuration (structure)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: ipython3

   cg.coarse_grain_structure(str(input_dir.joinpath(pdb_file)), "out/sds_pdb2cg.gro")
   cg.coarse_grain_structure(str(input_dir.joinpath(gro_file)), "out/sds_gro2cg.pdb")
   cg.coarse_grain_structure(str(input_dir.joinpath(pdb_file)), "out/sds_pdb2cg.pdb")
   cg.coarse_grain_structure(str(input_dir.joinpath(gro_file)), "out/sds_gro2cg.gro")

.. code-block:: text

   <shapes.stage.protomolecularsystem.MolecularSystem at 0x7d7737af9e50>

Coarse Graining trajectory
~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: ipython3

   cg.coarse_grain_trajectory(str(input_dir.joinpath(gro_file)), str(input_dir.joinpath(dcd_file)), "out/sds_cg_from_gro.dcd")
   cg.coarse_grain_trajectory(str(input_dir.joinpath(pdb_file)), str(input_dir.joinpath(dcd_file)), "out/sds_cg_from_pdb.dcd")

.. code-block:: text

   ==============
     DCD header
   --------------
   dcd type     = CORD
   dcd # frames = 102 (351860 bytes each)
   dcd 1st step = 0
   dcd # stride = 1
   dcd fin step = 102
   dcd # steps  = 0 101
   dcd timestep = 1.0 -> 1.0
   --------------
   dcd var cell = 1  (1 = CHARMM unit cell blocks present)
   --------------
   dcd # titles = 2
   dcd title  1 = 'Created by DCD plugin'
   dcd title  2 = 'REMARKS Created 22 January, 2025 at 13:50'
   creator vers = 24 (> 0 for CHARMM 22+ or NAMD 2.5+)
   --------------
   total atoms  = 29315
   fixed atoms  = 0
   ==============

   ==============
     DCD header
   --------------
   dcd type     = CORD
   dcd # frames = 102 (351860 bytes each)
   dcd 1st step = 0
   dcd # stride = 1
   dcd fin step = 102
   dcd # steps  = 0 101
   dcd timestep = 1.0 -> 1.0
   --------------
   dcd var cell = 1  (1 = CHARMM unit cell blocks present)
   --------------
   dcd # titles = 2
   dcd title  1 = 'Created by DCD plugin'
   dcd title  2 = 'REMARKS Created 22 January, 2025 at 13:50'
   creator vers = 24 (> 0 for CHARMM 22+ or NAMD 2.5+)
   --------------
   total atoms  = 29315
   fixed atoms  = 0
   ==============

Visualise the reference CG configuration in NGLView
---------------------------------------------------

In the cell below add ``spacefill`` representation to scale it up.

.. code-block:: ipython3

   import nglview as nv
   from nglview import NGLWidget
   from nglview.datafiles import PDB, GRO

   outgro = "sds_cg.gro"
   view = nv.show_structure_file("out/sds_cg.pdb", gui=True)
   #view = nv.show_structure_file("out/sds_cg.pdb", gui=True, asTrajectory=True)
   # uncomment if GUI menus do not show up
   # view.gui_style = "NGL"
   view.add_representation('spacefill', {'radius': 5.0}) # Sets a larger atom size
   view.camera = 'orthographic'
   view

.. code-block:: text

   NGLWidget()
