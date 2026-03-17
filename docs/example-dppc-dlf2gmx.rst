.. _DLF2GMX_DPPC:

**Creating Gromacs topology inputs using DL_FIELD**
===================================================

**Author: Andrey Brukhno**

DL_FIELD is a software package that can generate seeding molecular setups, including topology 
and force-field inputs, starting with a single molecule configuration in PDB or XYZ format.
DL_FIELD provides script ``dlf2gmx.bsh`` for creating input files for Gromacs. To be able to
run the script conveniently from any working directory, users are advised to copy the script 
from the DL_FIELD installation location to their ``$HOME/bin`` directory.

.. note::
  DL_FIELD is a separate software developed and maintained by Dr. Chin Yong (SCD, STFC, UKRI).
  Shapespyer does not include DL_FIELD and the user has to obtain and install it separately.
  For installation instructions and license terms, please refer to DL_FIELD webpage on the CCP5 website: 
  `DL_FIELD software <https://www.ccp5.ac.uk/dl_field/>`_

To follow the tutorial, change to ``shapespyer/examples/DLF2GMX_DPPC``. 
If starting from ``shapespyer/``:

.. code-block:: text

  $ cd examples/DLF2GMX_DPPC
  $ ls inp
  DPPC_smiles.pdb  dl_field.control_org  dl_field.control_temp  dl_f_path_temp

The directory ``inp`` contains exemplar input files for this example: the configuration file for 
a DPPC lipid (``DPPC_smiles.pdb``), the **reference** DL_FIELD *control* file (``dl_field.control_org``) 
and the **template** *control* and *path* files for the DL_FIELD run (``dl_field.control_temp`` 
and ``dl_f_path_temp``).

Check the help page of the script:

.. code-block:: text

  $ dlf2gmx.bsh --help

  //////////////////////////////////////////////////////////////
  //                                                          //
  //   Script for running 'dl_field' tool directly from PWD   //
  //   Author: Dr Andrey Brukhno (c) December 2025,           //
  //           Daresbury Laboratory, SCD, STFC/UKRI           //
  //                                                          //
  //////////////////////////////////////////////////////////////

  --------------
  Prerequisites:
  --------------

  export DLF="/path/to/dl_field"

  'dl_f_path_temp' - template path file 
  must be found in '/path/to/dl_field' (e.g. '$HOME/dl_f_4.13b')

  'dl_field.control_temp' - template control file
  must be found in the current (or target) directory.

  ------
  Usage:
  ------
  > dlf2gmx.bsh -h
  > dlf2gmx.bsh --help
  > dlf2gmx.bsh <config_name.pdb> <output_base_name>


As the help indicates, the user needs to set an environment variable ``DLF`` pointing to 
the DL_FIELD installation directory. For example, if DL_FIELD is installed in user's home 
directory, set the variable as follows (adjust the command for your installation path):

.. code-block:: text

  $ export DLF=$HOME/dl_f_4.13b
  
Two template files need to be present: ``dl_f_path_temp`` in the DL_FIELD installation 
directory and ``dl_field.control_temp`` (in the current working directory, if it is not 
found in the installation location).

The script accepts two input arguments: the input configuration file (PDB or XYZ format) 
and the base name for the output files. Since DL_FIELD uses a generic base name (`gromacs`) 
for Gromacs-style outputs, the script renames the outputs with the user-specified base name 
after the DL_FIELD run is complete.

.. note::
  For this example the template files are provided in directory ``inp`` for reference. The user 
  **must not modify** the lines containing template keywords starting with the hash symbol ``#`` 
  (e.g. ``#UWD/#CONF``) in these files! Instead, the user can copy ``dl_field.control_temp`` 
  to the working directory and make sure that ``dl_f_path_temp`` is found in the DL_FIELD 
  installation location.

It is also important to keep two records in ``dl_field.control_temp`` unchanged:

.. code-block:: text

  1         * Periodic condition ? 0=no, other number = type of box (see below)
  ...
  1         * Position solute at origin? 1 = yes, 0=no 

so that the solute species are positioned correctly in the simulation box according to the Gromacs convention, 
i.e. the solutes' center of mass is placed at the origin which coincides with the center of the box.

.. note::
  Even if the template control file is not found in the current directory, the script will 
  attempt to proceed with the default template provided with DL_FIELD.

To run the script, use the following command:

.. code-block:: text

  $ dlf2gmx.bsh inp/DPPC_smiles.pdb DPPC_smiles_dlf

  Template input file 'dl_field.control_temp' not found in the current directory!

  Will use template 'dl_field.control_temp' provided with DL_FIELD.

  Amending 'dl_field.control' based on the user input.

  Entering DL_FIELD install location ...

  Backing up 'dl_f_path' file in DL_FIELD install location.
  renamed 'dl_f_path' -> 'dl_f_path_bkp'

  DLF output path is set to 'dlf_output#' in the current directory.

  Running 'dl_field' ...


  ----------------------------------------------
                  DL_FIELD 4.12                 
            Chin W. Yong, STFC (May 2025)       
  ----------------------------------------------
  DL_FIELD Control file title:
  ************************************
  Control file title. For DL_FIELD 4.10 
  ************************************

  Molecular Group summary:
  Group 1  number of different residue: 1  total atoms: 130   residue: DPPC

  Total atom = 130
  Set up information for POTENTIAL charmm36_lipid
  Time taken since program starts: 0.05 s 

  Analysing Molecular Group: 1

  Assigning potential parameters...
  For Molecular Group 1 - 1
  Finish assigning.

  Structures have been converted successfully.


  Free up remaining memory...

  For DL_POLY: Files created - dl_poly.CONFIG and dl_poly.FIELD

  For Gromacs: Number of gromacsX.itp file(s) created: 1
  X = 1

  Program executed successfully. Thank you for using DL_FIELD.

  Time taken for conversion: 0.13 s 

  Getting back to the working directory ...

  Latest output is in 'dlf_output1'

  ./dlf_output1/gromacs.mdp -> dlf_output1/DPPC_smiles_dlf.mdp
  ./dlf_output1/gromacs.top -> dlf_output1/DPPC_smiles_dlf.top
  ./dlf_output1/gromacs1.itp -> dlf_output1/DPPC_smiles_dlf.itp
  ./dlf_output1/gromacs.gro -> dlf_output1/DPPC_smiles_dlf.gro

.. note::
  If the template control file is missing from the DL_FIELD installation directory, 
  the user can copy the template from ``inp`` directory to the current directory
  and re-run the script.

.. code-block:: text

  $ cp inp/dl_field.control_temp ./

  $ dlf2gmx.bsh inp/DPPC_smiles.pdb DPPC_smiles_dlf

  Backing up 'dl_field.control' file in the current directory.
  renamed 'dl_field.control' -> 'dl_field.control_bkp'

  Amending 'dl_field.control' based on the user input.

  Entering DL_FIELD install location ...

  Backing up 'dl_f_path' file in DL_FIELD install location.
  renamed 'dl_f_path' -> 'dl_f_path_bkp'

  DLF output path is set to 'dlf_output#' in the current directory.

  Running 'dl_field' ...


  ----------------------------------------------
                  DL_FIELD 4.12                 
            Chin W. Yong, STFC (May 2025)       
  ----------------------------------------------
  DL_FIELD Control file title:
  ************************************
  Control file title. For DL_FIELD 4.10 
  ************************************

  Molecular Group summary:
  Group 1  number of different residue: 1  total atoms: 130   residue: DPPC

  Total atom = 130
  Set up information for POTENTIAL charmm36_lipid
  Time taken since program starts: 0.05 s 

  Analysing Molecular Group: 1

  Assigning potential parameters...
  For Molecular Group 1 - 1
  Finish assigning.

  Structures have been converted successfully.


  Free up remaining memory...

  For DL_POLY: Files created - dl_poly.CONFIG and dl_poly.FIELD

  For Gromacs: Number of gromacsX.itp file(s) created: 1
  X = 1

  Program executed successfully. Thank you for using DL_FIELD.

  Time taken for conversion: 0.14 s 

  Getting back to the working directory ...

  Latest output is in 'dlf_output2'

  ./dlf_output2/gromacs.mdp -> dlf_output2/DPPC_smiles_dlf.mdp
  ./dlf_output2/gromacs.top -> dlf_output2/DPPC_smiles_dlf.top
  ./dlf_output2/gromacs1.itp -> dlf_output2/DPPC_smiles_dlf.itp
  ./dlf_output2/gromacs.gro -> dlf_output2/DPPC_smiles_dlf.gro

.. note::
  Every time you run the script in the same directory, new output subdirectories 
  (``dlf_output1``, ``dlf_output2``, etc.) are created to avoid overwriting previous outputs.

The generated Gromacs-style input files can be found in the created output subdirectory. 
For example, in the latter case, the files are located in ``dlf_output2``.