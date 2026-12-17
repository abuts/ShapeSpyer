.. _API_INPUT:

**API: Input from multiple files**
==================================

**Author: Andrey Brukhno**

.. note::
  **The Interactive Jupyter notebook** for this example can be found in ``shapespyer/examples/API_INPUT``.
  In case the user alters and/or breaks the code in iPython code blocks, the **reference tutorial page**
  can be found in the same folder or here: :doc:`API_INPUT_TUT <API_INPUT_multiple_files>`

.. toctree::
   :hidden:

   API_INPUT_multiple_files


If necessary, follow the Shapespyer installation instructions:
https://simnavi.gitlab.io/shapespyer.io/installation.html

This notebook illustrates reading template molecules’ coordinates from
multiple input files, e.g. ``.gro`` or ``.pdb``, sequentially by using
API rather than ``shape`` tool. Using API calls this way is useful in
custom scripts when the coordinates of template molecules are stored in
separate files, e.g. one molecule per file.

.. note::
    Either ``groFile`` or ``pdbFile`` can be used in arbitray order.

.. code:: ipython3

    # Uncomment the following 4 lines to see log messages in this notebook:
    # import logging
    # logger = logging.getLogger()
    # logger.setLevel(logging.DEBUG)
    # logging.debug("test")
    
    from shapes.ioports import ioconfig, iofield, iogro, iopdb
    from shapes.ioports.ioframe import CellParameters #, DCDFrame
    
    # groFile reading several input files
    
    cell = CellParameters()
    input_data = {
        "header": [],
        "simcell": CellParameters(),
        "molsinp": [],
        "resnames": ["POPC", "CHOL"],
        "resids": [],
        "lscale": 1.0,
        "sbuff": 1.0,
    }
    
    print(f"\nInput data: {input_data}")
    
    fgro = iogro.groFile("inp/POPC-CHOL.gro")
    fgro.readInMols(input_data)
    print(f"\nRead-in GRO cbox: {input_data['simcell']}")
    print(f"\nRead-in GRO mols: {input_data['molsinp']}")
    
    #fgro = iogro.groFile("inp/POPC.gro")
    fgro.set_fullname("inp/POPC.gro")
    fgro.readInMols(input_data)
    print(f"\nRead-in GRO mols: {input_data['molsinp']}")
    
    #fgro = iogro.groFile("inp/CHOL.gro")
    fgro.set_fullname("inp/CHOL.gro")
    fgro.readInMols(input_data)
    print(f"\nRead-in GRO mols: {input_data['molsinp']}")
    print(f"\nRead-in TOT cbox: {input_data['simcell']}\n")
    
    # NOTE how the number of items (nitems) in a MoleculeSet is incremented 
    # upon reading in another instance of the corresponding molecule

.. code:: text
    
    Input data: {'header': [], 'simcell': 
    CellParameters(a = 0.0, b = 0.0, c = 0.0; alpha = 90.0, beta  = 90.0, gamma = 90.0; stime = 0.0; populated = False), 'molsinp': [], 'resnames': ['POPC', 'CHOL'], 'resids': [], 'lscale': 1.0, 'sbuff': 1.0}
    
    Read-in GRO cbox: 
    CellParameters(a = 5.0, b = 5.0, c = 10.0; alpha = 90.0, beta  = 90.0, gamma = 90.0; stime = 0.0; populated = True)
    
    Read-in GRO mols: [MoleculeSet => { index: 0, name: 'POPC', type: 'input', mass: 0.0, charge: 0.0, nitems: 1;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }, MoleculeSet => { index: 1, name: 'CHOL', type: 'input', mass: 0.0, charge: 0.0, nitems: 1;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }]
    
    Read-in GRO mols: [MoleculeSet => { index: 0, name: 'POPC', type: 'input', mass: 0.0, charge: 0.0, nitems: 2;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }, MoleculeSet => { index: 1, name: 'CHOL', type: 'input', mass: 0.0, charge: 0.0, nitems: 1;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }]
    
    Read-in GRO mols: [MoleculeSet => { index: 0, name: 'POPC', type: 'input', mass: 0.0, charge: 0.0, nitems: 2;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }, MoleculeSet => { index: 1, name: 'CHOL', type: 'input', mass: 0.0, charge: 0.0, nitems: 2;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }]
    
    Read-in TOT cbox: 
    CellParameters(a = 5.0, b = 5.0, c = 10.0; alpha = 90.0, beta  = 90.0, gamma = 90.0; stime = 0.0; populated = True)
  
.. note:: 
    The number of items (nitems) in a ``MoleculeSet`` is incremented 
    upon reading in another instance of the respective molecule.

.. code:: ipython3

    # pdbFile reading after groFile reading input files first
    
    input_data["resnames"].append("CHL1")
    
    fpdb = iopdb.pdbFile("inp/VL_CHL1.pdb")
    fpdb.readInMols(input_data)
    print(f"\nRead-in PDB mols: {input_data['molsinp']}")
    
    input_data["resnames"]="POPC"
    
    fpdb = iopdb.pdbFile("inp/VL_POPC.pdb")
    fpdb.readInMols(input_data)
    print(f"\nRead-in ALL mols :{input_data['molsinp']}")
    print(f"\nRead-in TOT cbox :{input_data['simcell']}")

.. code:: text

    No CRYST record found in PDB file 'inp/VL_CHL1.pdb' - cell dimensions will be estimated based on bounding box!
    No CRYST record found in PDB file 'inp/VL_POPC.pdb' - cell dimensions will be estimated based on bounding box!

.. code:: text
    
    Read-in PDB mols: [MoleculeSet => { index: 0, name: 'POPC', type: 'input', mass: 0.0, charge: 0.0, nitems: 2;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }, MoleculeSet => { index: 1, name: 'CHOL', type: 'input', mass: 0.0, charge: 0.0, nitems: 2;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }, MoleculeSet => { index: 2, name: 'CHL1', type: 'input', mass: 0.0, charge: 0.0, nitems: 1;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }]
    
    Read-in ALL mols :[MoleculeSet => { index: 0, name: 'POPC', type: 'input', mass: 0.0, charge: 0.0, nitems: 3;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }, MoleculeSet => { index: 1, name: 'CHOL', type: 'input', mass: 0.0, charge: 0.0, nitems: 2;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }, MoleculeSet => { index: 2, name: 'CHL1', type: 'input', mass: 0.0, charge: 0.0, nitems: 1;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }]
    
    Read-in TOT cbox :
    CellParameters(a = 15.747, b = 11.596, c = 29.233; alpha = 90.0, beta  = 90.0, gamma = 90.0; stime = 0.0; populated = True)


.. note::
    You need to re-run all the above code-cells if you get the following error:

    ``AttributeError: 'str' object has no attribute 'append'``

.. note:: 
    A new ``MoleculeSet`` is appended to the list of MoleculeSets, 
    i.e. ``input_data["molsinp"]``, when a new residue name “CHL1” is encountered.

.. note:: 
    The simulation cell, i.e. ``input_data["simbox"]`` field, was updated to accommodate 
    new molecules, i.e. “CHL1” and “POPC”, not fitting in the original cell dimensions 
    (due to translation relative to the earlier read-in molecules).

.. note:: 
    The cell dimensions are updated only if ``input_data["sbuff"] > 0.0``, 
    in which case a solvation buffer is created by adding 1 nm to each cell 
    dimension (detemined by the bounding box).

.. code:: ipython3

    # pdbFile reading several input file
    
    # NOTE: If one resets the input_data dictionary, the previously read-in data 
    # (in "molsinp" and "simcell" fields) will be lost!
    #
    # cell = CellParameters()
    # input_data = {
    #     "header": [],
    #     "simcell": CellParameters(),
    #     "molsinp": [],
    #     "resnames": ["POPC", "CHL1", "PSM"],
    #     "resids": [],
    #     "lscale": 1.0,
    #     "sbuff": 1.0,
    # }
    
    # Below the newly read molecules will be added to the existing MoleculeSet(s)
    # whereas a new MoleculeSet will be automatically created for "PSM" molecules
    
    # Reset "simcell" field with new CellParameters() object
    input_data["simcell"]=CellParameters()
    
    # Reset "resnames" field to read "PSM" molecules
    input_data["resnames"]=["POPC", "CHL1", "PSM"]
    
    fpdb = iopdb.pdbFile("inp/POPC-CHOL-PSM_singles.pdb")
    fpdb.readInMols(input_data)
    print(f"\nRead-in PDB cbox:{input_data['simcell']}")
    print(f"\nRead-in PDB mols:{input_data['molsinp']}")
    
    fpdb = iopdb.pdbFile("inp/VL_PSM.pdb")
    fpdb.readInMols(input_data)
    print(f"\nRead-in PDB mols:{input_data['molsinp']}")
    
    fpdb = iopdb.pdbFile("inp/VL_CHL1.pdb")
    fpdb.readInMols(input_data)
    print(f"\nRead-in PDB mols:{input_data['molsinp']}")
    
    fpdb = iopdb.pdbFile("inp/VL_POPC.pdb")
    fpdb.readInMols(input_data)
    print(f"\nRead-in PDB mols:{input_data['molsinp']}")
    
    print(f"\nRead-in PDB cbox:{input_data['simcell']}")
    
    # %tb


.. code:: text

    No CRYST record found in PDB file 'inp/POPC-CHOL-PSM_singles.pdb' - cell dimensions will be estimated based on bounding box!
    No CRYST record found in PDB file 'inp/VL_PSM.pdb' - cell dimensions will be estimated based on bounding box!
    No CRYST record found in PDB file 'inp/VL_CHL1.pdb' - cell dimensions will be estimated based on bounding box!
    No CRYST record found in PDB file 'inp/VL_POPC.pdb' - cell dimensions will be estimated based on bounding box!


.. code:: text

    
    Read-in PDB cbox:
    CellParameters(a = 15.747, b = 18.275, c = 39.839; alpha = 90.0, beta  = 90.0, gamma = 90.0; stime = 0.0; populated = True)
    
    Read-in PDB mols:[MoleculeSet => { index: 0, name: 'POPC', type: 'input', mass: 0.0, charge: 0.0, nitems: 4;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }, MoleculeSet => { index: 1, name: 'CHOL', type: 'input', mass: 0.0, charge: 0.0, nitems: 2;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }, MoleculeSet => { index: 2, name: 'CHL1', type: 'input', mass: 0.0, charge: 0.0, nitems: 2;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }, MoleculeSet => { index: 3, name: 'PSM', type: 'input', mass: 0.0, charge: 0.0, nitems: 1;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }]
    
    Read-in PDB mols:[MoleculeSet => { index: 0, name: 'POPC', type: 'input', mass: 0.0, charge: 0.0, nitems: 4;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }, MoleculeSet => { index: 1, name: 'CHOL', type: 'input', mass: 0.0, charge: 0.0, nitems: 2;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }, MoleculeSet => { index: 2, name: 'CHL1', type: 'input', mass: 0.0, charge: 0.0, nitems: 2;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }, MoleculeSet => { index: 3, name: 'PSM', type: 'input', mass: 0.0, charge: 0.0, nitems: 2;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }]
    
    Read-in PDB mols:[MoleculeSet => { index: 0, name: 'POPC', type: 'input', mass: 0.0, charge: 0.0, nitems: 4;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }, MoleculeSet => { index: 1, name: 'CHOL', type: 'input', mass: 0.0, charge: 0.0, nitems: 2;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }, MoleculeSet => { index: 2, name: 'CHL1', type: 'input', mass: 0.0, charge: 0.0, nitems: 3;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }, MoleculeSet => { index: 3, name: 'PSM', type: 'input', mass: 0.0, charge: 0.0, nitems: 2;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }]
    
    Read-in PDB mols:[MoleculeSet => { index: 0, name: 'POPC', type: 'input', mass: 0.0, charge: 0.0, nitems: 5;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }, MoleculeSet => { index: 1, name: 'CHOL', type: 'input', mass: 0.0, charge: 0.0, nitems: 2;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }, MoleculeSet => { index: 2, name: 'CHL1', type: 'input', mass: 0.0, charge: 0.0, nitems: 3;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }, MoleculeSet => { index: 3, name: 'PSM', type: 'input', mass: 0.0, charge: 0.0, nitems: 2;
     rvec: Vec3[0.0, 0.0, 0.0];
     rcog: Vec3[0.0, 0.0, 0.0] }]
    
    Read-in PDB cbox:
    CellParameters(a = 15.747, b = 18.275, c = 39.839; alpha = 90.0, beta  = 90.0, gamma = 90.0; stime = 0.0; populated = True)



