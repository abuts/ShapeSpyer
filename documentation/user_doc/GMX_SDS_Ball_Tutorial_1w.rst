GROMACS Workflow for SDS (SodiumDodecylSulphate) micelles
=========================================================

If necessary, follow the Shapespyer installation instructions: `https://simnavi.gitlab.io/shapespyer.io/installation.html <https://simnavi.gitlab.io/shapespyer.io/installation.html>`__

This tutorial describes how to create basic **ring** and **ball** structures starting with either a pre-exisitng template configuration or a SMILES string for SDS surfactant.

SDS has a positively charged headgroup (SO4-) and a hydrophobic tail of 12 hydrocarbon groups, i.e. it is an anionic 'surfactant' (*surface active agent*). SDS is commonly used as a detergent and emulsifier in cleaning products, personal care products, and in protein electrophoresis.

.. image:: images/SDS_VMD_CPK_SOminus.png
   :alt: SDS molecule

The directory (``examples/GMX_SDS_Ball``) contains exemplar inputs and outputs for the workflow in the case of pure SDS systems. The objective is to train users to perform the following tasks:

1. Generating 3D configuration for a chemical compound (molecule) based on its SMILES string

2. Arranging molecules in a planar 'ring' (disc) configuration

3. Generating a spherical micelle, or a monolayer 'ball' structure

4. Generating a spherical vesicle, or a multilayer 'ball' structure

5. Generating a cylindrical stack, or a monolayer 'rod' topped with hemispherical caps

6. Preparing and running equilibration simulation and and post-simulation analyses for a micelle

Directory structure
-------------------

``inp`` contains the required input files:

``inp/*.sml`` - text file(s) with SMILES strings (e.g. smiles_SDS.sml)

``inp/*.gro`` - molecule 3D coordinates in Gromacs (``.gro``) format (e.g. SDS-single1.gro)

``inp/*.pdb`` - molecule 3D coordinates in PDB format (e.g. config_SO4C12_smiles.pdb)

``ref-out`` - contains sample (reference) output files generated based on inputs in ``inp``

``ref-equil*`` - reference files for equilibration runs to compare with

``ref-equil*/toppar`` - Gromacs-formatted files that define topologies (e.g. ``<species>.itp``), force-fields (e.g. ``forcefield.itp``) and MD simulation parameters (e.g. ``equil*.mdp``), but also seeding coordinate files for ionic species (e.g. ``single_ion*.gro``).

NOTE: User is strongly advised to be careful not to overwrite the files in ``inp`` and ``ref*`` directories, but instead create their own:

``usr-*`` - directories where user can store their outputs and execute short equilibration runs

Prerequisites and necessary imports:
------------------------------------

Before attempting to follow this tutorial, user has to make sure that the necessary packages are installed in their environment: ``numpy``, ``matplotlib``, ``nglview``, ``ipywidgets``.

User needs to also make sure that ``usr-out`` subdirectory is present (if not, create it: ``mkdir usr-out``).

.. code-block:: ipython3

   import os
   # visualisation
   import nglview as nv
   from nglview import NGLWidget
   from nglview.datafiles import PDB, XTC
   # math and plotting tools
   import numpy as np
   import matplotlib.pyplot as plt
   # layout control
   from ipywidgets import Layout, Box

   box_layout = Layout(display='flex',
                       flex_flow='column',
                       width='100%') #save the box_layout for all visualisations

Before proceeding any further, ensure that the current directory path ends with ``GMX_SDS_Ball``:

.. code-block:: ipython3

   !pwd
   !echo
   # NOTE:
   # uncomment the following command if `pwd` finishes with `examples`
   # OR
   # comment out the following command if `pwd` finishes with `SDS_Ball`
   #
   #%cd ./GMX_SDS_Ball
   #
   # list the contents of inp
   !ls inp

   # need to add 'shapespyer/scripts' to the user's PATH variable (do it only once!)
   #!export PATH=$PATH:~/Desktop/shapespyer/scripts

   # If installation of the package was done correctly (with $(pwd)), nothing to do:
   #%env PATH

.. code-block:: text

   /home/user/shapespyer/examples/GMX_SDS_Ball

   config_C12SO4_smiles.gro     config_SO4C12_smiles.gro	   SDS-single1.gro
   config_SDS_smiles.gro	     config_SO4C12_smiles.pdb	   SDS-single2.gro
   config_SO4C12_smiles_az.gro  configS_SO4C12_smiles_az.pdb  smiles_SDS.sml

A few sample coordinate files are provided (in Gromacs format) as well as an ``.sml`` file containing two alternative representations of SDS in SMILES format. The latter can be used as input for ``shape`` script to generate a 3D configuration of the SDS molecule of *idealised* chemical geometry (see below).

One can check the contents of, say, ``inp/SDS-single1.gro`` (change the file name on the command below to see the contents of the ``.pdb`` file):

.. code-block:: ipython3

   !cat inp/SDS-single1.gro

.. code-block:: text

   SDS single molecule (sample 1)
   42
       1SDS      S    1   5.130   5.590   3.097
       1SDS    OS1    2   5.004   5.494   3.077
       1SDS    OS2    3   5.230   5.495   3.139
       1SDS    OS3    4   5.095   5.684   3.199
       1SDS    OS4    5   5.162   5.653   2.967
       1SDS     C1    6   4.890   5.493   3.165
       1SDS    H11    7   4.798   5.497   3.101
       1SDS    H12    8   4.885   5.582   3.229
       1SDS     C2    9   4.873   5.366   3.257
       1SDS    H21   10   4.877   5.275   3.193
       1SDS    H22   11   4.958   5.360   3.326
       1SDS     C3   12   4.740   5.370   3.341
       1SDS    H31   13   4.656   5.377   3.270
       1SDS    H32   14   4.741   5.465   3.399
       1SDS     C4   15   4.703   5.256   3.443
       1SDS    H41   16   4.734   5.157   3.404
       1SDS    H42   17   4.756   5.273   3.539
       1SDS     C5   18   4.550   5.251   3.473
       1SDS    H51   19   4.494   5.257   3.377
       1SDS    H52   20   4.525   5.344   3.528
       1SDS     C6   21   4.488   5.131   3.550
       1SDS    H61   22   4.496   5.147   3.660
       1SDS    H62   23   4.378   5.133   3.532
       1SDS     C7   24   4.538   4.988   3.516
       1SDS    H71   25   4.581   4.984   3.414
       1SDS    H72   26   4.447   4.923   3.515
       1SDS     C8   27   4.636   4.929   3.620
       1SDS    H81   28   4.737   4.969   3.600
       1SDS    H82   29   4.600   4.968   3.716
       1SDS     C9   30   4.638   4.777   3.640
       1SDS    H91   31   4.555   4.736   3.580
       1SDS    H92   32   4.732   4.735   3.599
       1SDS    C10   33   4.616   4.722   3.784
       1SDS   H101   34   4.514   4.752   3.813
       1SDS   H102   35   4.613   4.612   3.781
       1SDS    C11   36   4.706   4.766   3.902
       1SDS   H111   37   4.752   4.863   3.883
       1SDS   H112   38   4.633   4.785   3.983
       1SDS    C12   39   4.811   4.672   3.963
       1SDS   H121   40   4.800   4.567   3.935
       1SDS   H122   41   4.806   4.677   4.073
       1SDS   H123   42   4.913   4.704   3.935
      8.24000   8.24000   8.24000

**NOTE:** User is advised to check both initial (input) and final (output) molecular structures (.gro, .xyz, .pdb) visually with the aid of graphical visualisation tools such as **NGL Viewer** (`https://github.com/nglviewer/nglview <https://github.com/nglviewer/nglview>`__), or **VMD** (`https://www.ks.uiuc.edu/Research/vmd/ <https://www.ks.uiuc.edu/Research/vmd/>`__).

Here we use NGL Viewer to visulaise ``inp/SDS-single1.gro``. Alternatively, one could view the molecule in VMD.

.. code-block:: ipython3

   view = nv.show_structure_file('inp/SDS-single1.gro')
   view

.. code-block:: text

   NGLWidget()

0. Molecule 3D configuration from a SMILES string
-------------------------------------------------

In order to generate the 3D structure (coordinates) of a molecule, corresponding to a particular **SMILES string** found in an ``.sml`` file, user has to check the contents of the file (``smiles_SDS.sml`` in this case) and note the name or the chemical formula for the chosen SMILES string.

The format of entries in an ``.sml`` file is as follows:

.. code-block:: text

   C12SO4   SDS   CCCCCCCCCCCCOS(=O)(=O)[O-]  
   ^^^^^^^  ^^^  ^^^^^^^^^^^^^^^^^^^^^^^^^^^  
   chem.f.  name  SMILES string

Check the contents of ``inp/smiles_SDS.sml``:

.. code-block:: ipython3

   !cat inp/smiles_SDS.sml

.. code-block:: text

   #
   # SMILES for SDS molecule
   #
   # Hydrogens are added automatically:
   C12SO4  SDS  CCCCCCCCCCCCOS(=O)(=O)[O-]
   SO4C12  SDS  S([O-])(=O)(=O)OCCCCCCCCCCCC
   #
   # Including hydrogens in the chemical formula:
   C12H25SO4  SDS  CCCCCCCCCCCCOS(=O)(=O)[O-]
   SO4C12H25  SDS  S([O-])(=O)(=O)OCCCCCCCCCCCC
   #
   # END OF SMILES
   #
   Box
   1.0 1.0 1.0

**NOTE:** A SMILES record represents the molecule's chemical structure as a text string following a specific SMILES format, which allows to conveniently encode diverse chemical structures inclduing topologies with branches, loops (rings) and repeating units (recently). (see Weininger D (February 1988). *"SMILES, a chemical language and information system. 1. Introduction to methodology and encoding rules".* Journal of Chemical Information and Computer Sciences. 28 (1): 31 - doi:10.1021/ci00057a005, `https://en.wikipedia.org/wiki/Simplified_molecular-input_line-entry_system <https://en.wikipedia.org/wiki/Simplified_molecular-input_line-entry_system>`__)

**NOTE:** Shapespyer provides an entry-level SMILES parser that can read-in relatively simple SMILES strings that do not include hydrogen atoms explicitly (assigned automatically) nor any chirality descriptors. Other, more comprehensive, SMILES parsers-generators (and chemical formats converters) can be found, e.g. see OpenBabel Chemistry toolbox (`https://openbabel.org/index.html <https://openbabel.org/index.html>`__, `https://github.com/openbabel/openbabel <https://github.com/openbabel/openbabel>`__) or RDkit (`https://www.rdkit.org/ <https://www.rdkit.org/>`__, `https://github.com/rdkit/rdkit <https://github.com/rdkit/rdkit>`__).

**NOTE:** The purpose of the internal SMILES module in Shapespyer is to generate *idealised* 3D chemical geometries that are easier to fit into the (also idealised) initial molecular assemblies, which can often be more convenient for seeding MD simulations. Hence, energy minimisation and further relaxation of the chemical (and overall) structure is then done during the MD equilibration stages.

In the first instance, we will instruct ``shape`` script to pick up the SMILES string by searching for the compound's name: 'SDS', in which case the first found SMILES string will be used, skipping the rest of the SMILES definitions.

.. code-block:: ipython3

   !smiles -i inp/smiles_SDS.sml -o config -x .gro -r 'SDS' > smiles.log

**NOTE:** One can notice that option ``-i`` selects input file ``inp/smiles_SDS.sml`` (found in ``inp`` subdirectory), the resulting output (``config*`` and ``*.log``) files are saved in the current directory ``./`` by default.

**NOTE:** With the most recent version of Shapespyer (see ``develop`` branch) the log files are created automatically, so there is no need to redirect ``stdout`` to a file. Moreover, adding ``-v`` option for the script will increase the verbosity of the log messages.

We could use another option: ``--dio=inp,.`` to the same effect (see below).

Now we will select a specific SMILES string with the reduced chemical formula ``SO4C12``, where hydrogens are skipped for brevity since they are added automatically anyway:

.. code-block:: ipython3

   !smiles --dio=inp,. -i smiles_SDS.sml -o config -x .gro -r 'SO4C12' > smiles.log
   !ls *smiles*

.. code-block:: text

   config_SDS_smiles.gro		config_SO4C12_smiles.gro
   config_SDS_smiles.gro.inp.yaml	config_SO4C12_smiles.gro.inp.yaml
   config_SDS_smiles.gro.log	config_SO4C12_smiles.gro.log
   config_SDS_smiles.gro.yaml	config_SO4C12_smiles.gro.yaml

.. code-block:: ipython3

   !head -n 7 config_SDS_smiles.gro config_SO4C12_smiles.gro

.. code-block:: text

   ==> config_SDS_smiles.gro <==
   GRO coords for molecule set SDS from SMILES
   42
       1SDS     C1    1   0.566   1.236   1.647
       1SDS    H11    2   0.530   1.236   1.750
       1SDS    H12    3   0.530   1.325   1.596
       1SDS    H13    4   0.530   1.147   1.596
       1SDS     C2    5   0.720   1.236   1.647

   ==> config_SO4C12_smiles.gro <==
   GRO coords for molecule set SO4C12 from SMILES
   42
       1SDS     S1    1   0.522   1.236   1.685
       1SDS     O2    2   0.470   1.236   1.831
       1SDS     O3    3   0.470   1.362   1.612
       1SDS     O4    4   0.470   1.109   1.612
       1SDS     O5    5   0.677   1.236   1.685

We can visualise both configuration ``.gro`` files -- **note the order of atoms!**

.. code-block:: ipython3

   view1 = nv.show_structure_file('config_SDS_smiles.gro')
   #view1.control.spin([0, 0, 1], np.pi)
   view1.control.spin([0, 1, 0], np.pi*5/6)
   view2 = nv.show_structure_file('config_SO4C12_smiles.gro')
   #view2.control.spin([0, 0, 1], np.pi)
   view2.control.spin([0, 1, 0], np.pi*5/6)

   items = [view1, view2]
   box = Box(children=items, layout=box_layout)
   box

.. code-block:: text

   Box(children=(NGLWidget(), NGLWidget()), layout=Layout(display='flex', flex_flow='column', width='100%'))

**NOTE:** The canonical SMILES string for SDS starts with the terminal CH3 group, like in 'C12H25SO4', whereas the CHARMM / Gromacs topology files (.itp) follow a different convention -- indexing atoms starting from the other (head-group) end, like in 'SO4C12H25'.

**Throughout this tutorial we are using the latter convention for atom ordering, starting with S-atom.**

It is advisable to store the newly created files in ``usr-out`` directory to possibly use them later on:

.. code-block:: ipython3

   !mkdir -v usr-out
   !mv -v *smiles.gro *log usr-out/
   !ls usr-out

.. code-block:: text

   mkdir: created directory 'usr-out'
   renamed 'config_SDS_smiles.gro' -> 'usr-out/config_SDS_smiles.gro'
   renamed 'config_SO4C12_smiles.gro' -> 'usr-out/config_SO4C12_smiles.gro'
   renamed 'config_SDS_smiles.gro.log' -> 'usr-out/config_SDS_smiles.gro.log'
   renamed 'config_SO4C12_smiles.gro.log' -> 'usr-out/config_SO4C12_smiles.gro.log'
   config_SDS_smiles.gro	   config_SO4C12_smiles.gro
   config_SDS_smiles.gro.log  config_SO4C12_smiles.gro.log

**NOTE:** From here on we will use ``--dio`` option with ``usr-out`` as the output location, but sometimes as the inputs' location too (where the previously generated configurations can be used as input)!

1. Generating a ring
--------------------

**Ring** is the simplest molecular arrangement that ``shape`` script can generate. Rings serve also as the main *'building blocks'* when creating other assemblies, such as spheres, cylinders and vesicles. Therefore, it is important to master shaping up rings to perfection.

The following command will take file ``inp/SDS-single1.gro`` as input, create a molecular ring structure and store the output file with the coordinates in subdirectory ``usr-out``.

.. code-block:: ipython3

   !shape -v --dio=inp,usr-out -i SDS-single1.gro -o config1 -x .gro -s ring -r SDS -l 15 > shape.log
   !ls -rt usr-out/*ring*

.. code-block:: text

   usr-out/config1_SDS_ring_lr15_cr11.94A.gro.inp.yaml
   usr-out/config1_SDS_ring_lr15_cr11.94A.gro.yaml
   usr-out/config1_SDS_ring_lr15_cr11.94A.gro.log
   usr-out/config1_SDS_ring_lr15_cr11.94A.gro

where we used the following options:

**--dio** option specifies two directories (folders) where to (i) find input configuration files and (o) store output configuration files;

**-i** provides the name of the input file with the template coordinates of an SDS molecule;

**-o** and **-x** define the base-name and extension of the output file that will contain the coordinates of all the generated molecules placed in the requested (ring) configuration;

**-s** stands for the shape specification, which takes **ring** as an argument in this case;

**-r** stands for the residue name(s) to be found and matched in the input configuration file (**SDS** in this case);

**-l** takes a whole number as an argument, specifying the number of molecules in the ring.

Let us visualise generated ring structure (``usr-out/config1_SDS_ring_lr15.gro``) in NGL Viewer:

.. code-block:: ipython3

   view = nv.show_structure_file('usr-out/config1_SDS_ring_lr15_cr11.94A.gro', gui=True)
   # uncomment next line if the GUI menus don't pop up!
   view.gui_style = "NGL"

   view.control.spin([0, 0, 1], np.pi)
   #view.control.spin([0, 0.7071, 0.7071], np.pi)
   view

.. code-block:: text

   ThemeManager()

.. code-block:: text

   NGLWidget(gui_style='ngl')

**NOTE:** With the parameter ``gui=True`` in the ``view`` API (add it as the second argument in ``nv.show_structure_file()`` call), the **NGL Viewer GUI** pops up, providing the user with handy controls to manipulate the visualisation properties!

**NOTE:** If the original molecular configuration is not straight, the resulting structure will bear its '*orientation footprint*'.

There is, however, an option ``--fxz`` that allows for automatically 'flattening' the ring(s) by minimizing the molecules' 'thickness' in Z dimension:

.. code-block:: ipython3

   !shape --dio=inp,usr-out -i SDS-single1.gro -o config1 -x .gro --shape='ring' -r 'SDS' -l 15 --fxz > shape.log
   !ls usr-out/*ring*fxz*

   view = nv.show_structure_file('usr-out/config1_SDS_ring_lr15_cr11.94A_fxz.gro')
   # uncomment next line if the GUI menus don't pop up!
   #view.gui_style = "NGL"

   view.control.spin([0, 0, 1], np.pi)
   #view.control.spin([0, 0.7071, 0.7071], np.pi)
   view

.. code-block:: text

   usr-out/config1_SDS_ring_lr15_cr11.94A_fxz.gro
   usr-out/config1_SDS_ring_lr15_cr11.94A_fxz.gro.inp.yaml
   usr-out/config1_SDS_ring_lr15_cr11.94A_fxz.gro.log
   usr-out/config1_SDS_ring_lr15_cr11.94A_fxz.gro.yaml

.. code-block:: text

   NGLWidget()

**Rotate the view in order to see the effect of flattening!**

Now we will use the perfectly straight configuration generated earlier from SMILES starting with the head S-atom (index 0) and finishing with the end H-atom (index 41), so that the vector connecting them is almost perfectly aligned with the backbone.

.. code-block:: ipython3

   !shape --dio=usr-out -i config_SO4C12_smiles.gro -o configS -x .gro --shape='ring' -r 'SDS' -l 15 --mint=41 > shape.log
   !ls usr-out/configS*ring*

   view = nv.show_structure_file('usr-out/configS_SDS_mi41_ring_lr15_cr11.94A.gro')
   # uncomment next line if the GUI menus don't pop up!
   #view.gui_style = "NGL"

   view.control.spin([0, 0, 1], np.pi)
   view

.. code-block:: text

   usr-out/configS_SDS_mi41_ring_lr15_cr11.94A.gro
   usr-out/configS_SDS_mi41_ring_lr15_cr11.94A.gro.inp.yaml
   usr-out/configS_SDS_mi41_ring_lr15_cr11.94A.gro.log
   usr-out/configS_SDS_mi41_ring_lr15_cr11.94A.gro.yaml

.. code-block:: text

   NGLWidget()

**Rotate the view in order to check whether the new ring configuration is flat!**

Compare this to the ouput of the following command:

.. code-block:: ipython3

   !shape --dio=usr-out -i config_SO4C12_smiles.gro -o configS -x .gro --shape='ring' -r 'SDS' -l 15 --mint=33 --mext=2  > shape.log
   !ls usr-out/configS*mx*ring*

   view = nv.show_structure_file('usr-out/configS_SDS_mi33_mx2_ring_lr15_cr11.94A.gro')
   # uncomment next line if the GUI menus don't pop up!
   #view.gui_style = "NGL"

   view.control.spin([0, 0, 1], np.pi)
   view

.. code-block:: text

   usr-out/configS_SDS_mi33_mx2_ring_lr15_cr11.94A.gro
   usr-out/configS_SDS_mi33_mx2_ring_lr15_cr11.94A.gro.inp.yaml
   usr-out/configS_SDS_mi33_mx2_ring_lr15_cr11.94A.gro.log
   usr-out/configS_SDS_mi33_mx2_ring_lr15_cr11.94A.gro.yaml

.. code-block:: text

   NGLWidget()

**NOTE:** The two extra options in the latter command (``--mint`` and ``--mext``) allow for specifying the indices of two atoms that define molecule's '**bone vector**' bridging between the 'interior' and 'exterior' circles (surfaces, in general) in the generated structure. This convention enables additional flexibility for fine tuning the resulting molecular shape(s).

By default, ``shape`` uses the following 'bone' indices for SDS: ``--mint=38 --mext=0``, where the index of the *innermost* (or 'interior') atom is 38 (for C-atom in the terminal CH3 group) and the index of the *most external* (or 'exterior') atom is 0 (for S-atom in the head-group). The user is advised to always check the indexing convention in the input (seeding) files at hand and, if necessary, redefine the 'bone' vector accordingly by specifying ``--mint`` and ``--mext`` options explicitly.

**NOTE:** It is also possible to *revert the molecule's 'bone' vector* (by default starting at ``mint``-th and ending at ``mext``-th atoms), so that the indices of the two 'bone' atoms are swapped ('bone' atoms are placed at the 'interior' and 'exterior' circles or surfaces). This is achieved by invoking ``--rev`` flag (alternatively, one could also swap the between the ``--mint`` and ``--mext`` options):

.. code-block:: ipython3

   !shape --dio=usr-out -i config_SO4C12_smiles.gro -o configS -x .gro --shape='ring' -r 'SDS' -l 15 --rev > shape.log
   !ls usr-out/configS*ring*rev*

   view = nv.show_structure_file('usr-out/configS_SDS_ring_lr15_cr11.94A_rev.gro')
   # uncomment next line if the GUI menus don't pop up!
   #view.gui_style = "NGL"

   view.control.spin([0, 0, 1], np.pi)
   view

.. code-block:: text

   usr-out/configS_SDS_ring_lr15_cr11.94A_rev.gro
   usr-out/configS_SDS_ring_lr15_cr11.94A_rev.gro.inp.yaml
   usr-out/configS_SDS_ring_lr15_cr11.94A_rev.gro.log
   usr-out/configS_SDS_ring_lr15_cr11.94A_rev.gro.yaml

.. code-block:: text

   NGLWidget()

2. Generating a ball
--------------------

To generate a spherical micelle, we simply replace the option ``-s ring`` for ``-s ball``.

Since the straightened SDS configuration generated from SMILES allows for placing molecules closer to each (without atom clashes), we can use the ``--dmin`` option to reduce the minimal distance between the 'interior' atoms:

.. code-block:: ipython3

   !shape --dio=inp,usr-out -i config_SO4C12_smiles.gro -o configS -x .gro -s ball -r SDS --mint=41 -l 16 --dmin=0.4  > shape.log
   !ls usr-out/config*ball*

   view = nv.show_structure_file('usr-out/configS_SDS_mi41_ball_nmr80_lr16_cr10.19A_dm4A.gro')
   # uncomment next line if the GUI menus don't pop up!
   #view.gui_style = "NGL"

   view.control.spin([0, 0, 1], np.pi)
   view

.. code-block:: text

   usr-out/configS_SDS_mi41_ball_nmr80_lr16_cr10.19A_dm4A.gro
   usr-out/configS_SDS_mi41_ball_nmr80_lr16_cr10.19A_dm4A.gro.inp.yaml
   usr-out/configS_SDS_mi41_ball_nmr80_lr16_cr10.19A_dm4A.gro.log
   usr-out/configS_SDS_mi41_ball_nmr80_lr16_cr10.19A_dm4A.gro.yaml

.. code-block:: text

   NGLWidget()

**NOTE:** Here ``-l 16`` corresponds to the *number of molecules on the equatorial (largest) ring* in the spherical arrangement. With this option (``-l #``) some trial and error might be necessary to obtain the micelle size close to the desired one. The number of molecules that were generated can be found in the last line of the log file (it is 80 in this case). Also note ``_nmr80_`` suffix in the output file name.

One can, however, use a combination of other options (``--fill=fibo -n #``) for generating a 'ball' comprising a particular (arbitrary) number of molecules:

.. code-block:: ipython3

   !shape --dio=inp,usr-out -i config_SO4C12_smiles.gro -o configS -x .gro -s ball --fill=fibo -n90 -r SDS --mint=41 --dmin=0.4 > shape.log
   !ls usr-out/config*ball_nmf*

   view = nv.show_structure_file('usr-out/configS_SDS_mi41_ball_nmf90_cr12.28A_dm4A.gro')
   # uncomment next line if the GUI menus don't pop up!
   #view.gui_style = "NGL"

   view.control.spin([0, 0, 1], np.pi)
   view

.. code-block:: text

   usr-out/configS_SDS_mi41_ball_nmf90_cr12.28A_dm4A.gro
   usr-out/configS_SDS_mi41_ball_nmf90_cr12.28A_dm4A.gro.inp.yaml
   usr-out/configS_SDS_mi41_ball_nmf90_cr12.28A_dm4A.gro.log
   usr-out/configS_SDS_mi41_ball_nmf90_cr12.28A_dm4A.gro.yaml

.. code-block:: text

   NGLWidget()

The ``_nmf90_`` suffix in the output file name indicates the number of molecules in the generated molecular assembly.

**NOTE:** With options ``--fill=fibo --nmols=#`` a different algorithm is employed -- a so-called **Fibonacci spiral** on a spherical surface, i.e. the molecules are not arranged into circles of different latitudes, but rather follow a spiral arrangement, which you may be able to notice while rotating the structure above.

Generally, the 'Fibonacci spiral' algorithm aims to place points on a sphere as uniformly as possible while maintaining the average (surface) area per point. The drawback of this strategy is that the resulting points are not placed equidistantly and the resulting average density is normally lower than with the latitudal rings' placement. The clear advantage is, though, that arbitrary number of points (molecules) can be fitted on a unit sphere (after which one can blow the sphere up to the desired size).

3. Generating a vesicle
-----------------------

Above we only generated *monolayer* micelles.

One can also generate a *multi-layered ball* with alternating hydrophobic and hydrophilic shells:

.. code-block:: ipython3

   !shape --dio=inp,usr-out -i config_SO4C12_smiles.gro -o configS -x .gro -s ves -l 16 -r SDS --mint=41
   !ls usr-out/config*ves*

   view = nv.show_structure_file('usr-out/configS_SDS_mi41_ves_nmr654_lr16_cr12.73A.gro', gui=True)
   # uncomment next line if the GUI menus don't pop up!
   view.gui_style = "NGL"

   view.camera = 'orthographic'
   view

.. code-block:: text

   usr-out/configS_SDS_mi41_ves_nmr654_lr16_cr12.73A.gro
   usr-out/configS_SDS_mi41_ves_nmr654_lr16_cr12.73A.gro.inp.yaml
   usr-out/configS_SDS_mi41_ves_nmr654_lr16_cr12.73A.gro.log
   usr-out/configS_SDS_mi41_ves_nmr654_lr16_cr12.73A.gro.yaml

.. code-block:: text

   NGLWidget(gui_style='ngl')

**NOTE:** One can play with ``clipNear`` and ``clipFar`` controls in the **Preference** (or **Settings**) tab to get a desired cross-sectional view.

**NOTE:** It would make more sense with reverted atom order -- Why?.. Try adding the ``--rev`` option!

.. code-block:: ipython3

   !shape --dio=inp,usr-out -i config_SO4C12_smiles.gro -o configS -x .gro -s ves -l 16 -r SDS --mint=41 --rev
   !ls usr-out/config*ves*rev*

   view = nv.show_structure_file('usr-out/configS_SDS_mi41_ves_nmr654_lr16_cr12.73A_rev.gro', gui=True)
   # uncomment next line if the GUI menus don't pop up!
   view.gui_style = "NGL"

   view.camera = 'orthographic'
   view

.. code-block:: text

   usr-out/configS_SDS_mi41_ves_nmr654_lr16_cr12.73A_rev.gro
   usr-out/configS_SDS_mi41_ves_nmr654_lr16_cr12.73A_rev.gro.inp.yaml
   usr-out/configS_SDS_mi41_ves_nmr654_lr16_cr12.73A_rev.gro.log
   usr-out/configS_SDS_mi41_ves_nmr654_lr16_cr12.73A_rev.gro.yaml

.. code-block:: text

   NGLWidget(gui_style='ngl')

4. Generating a rod
-------------------

Next we generate a *rod* structure - a cylindrically shaped micelle with semi-spherical caps. This time we use keyword ``rod`` (instead of ``ring`` or ``ball``) and add the number of *turns* along its length by using an extra option '``-t 10``'. Note that the number of molecules necessary to form the caps is automatically adjusted to fit the arrangement.

.. code-block:: ipython3

   !shape --dio=usr-out -i config_SO4C12_smiles.gro -o configS -x .gro -s rod -r SDS -l 15 -t 10 > usr-out/shape_SDS_rod_l15_nt10.log
   !ls usr-out/config*rod*

   view = nv.show_structure_file('usr-out/configS_SDS_rod_nmr208_lr15_cr11.94A_nt10.gro')
   # uncomment next line if the GUI menus don't pop up!
   #view.gui_style = "NGL"

   view.control.spin([1, 0, 0], np.pi/2)
   #view.control.spin([0.7071, 0.7071, 0], np.pi/2)
   view.camera = 'orthographic'
   view

.. code-block:: text

   usr-out/configS_SDS_rod_nmr208_lr15_cr11.94A_nt10.gro
   usr-out/configS_SDS_rod_nmr208_lr15_cr11.94A_nt10.gro.inp.yaml
   usr-out/configS_SDS_rod_nmr208_lr15_cr11.94A_nt10.gro.log
   usr-out/configS_SDS_rod_nmr208_lr15_cr11.94A_nt10.gro.yaml

.. code-block:: text

   NGLWidget()

**Rotate the view in order to see the rod assembly oriented along the OZ axis!**

Let us now check all the generated files in ``usr-out``:

.. code-block:: ipython3

   !ls usr-out

.. code-block:: text

   config1_SDS_ring_lr15_cr11.94A_fxz.gro
   config1_SDS_ring_lr15_cr11.94A_fxz.gro.inp.yaml
   config1_SDS_ring_lr15_cr11.94A_fxz.gro.log
   config1_SDS_ring_lr15_cr11.94A_fxz.gro.yaml
   config1_SDS_ring_lr15_cr11.94A.gro
   config1_SDS_ring_lr15_cr11.94A.gro.inp.yaml
   config1_SDS_ring_lr15_cr11.94A.gro.log
   config1_SDS_ring_lr15_cr11.94A.gro.yaml
   config_SDS_smiles.gro
   config_SDS_smiles.gro.log
   config_SO4C12_smiles.gro
   config_SO4C12_smiles.gro.log
   configS_SDS_mi33_mx2_ring_lr15_cr11.94A.gro
   configS_SDS_mi33_mx2_ring_lr15_cr11.94A.gro.inp.yaml
   configS_SDS_mi33_mx2_ring_lr15_cr11.94A.gro.log
   configS_SDS_mi33_mx2_ring_lr15_cr11.94A.gro.yaml
   configS_SDS_mi41_ball_nmf90_cr12.28A_dm4A.gro
   configS_SDS_mi41_ball_nmf90_cr12.28A_dm4A.gro.inp.yaml
   configS_SDS_mi41_ball_nmf90_cr12.28A_dm4A.gro.log
   configS_SDS_mi41_ball_nmf90_cr12.28A_dm4A.gro.yaml
   configS_SDS_mi41_ball_nmr80_lr16_cr10.19A_dm4A.gro
   configS_SDS_mi41_ball_nmr80_lr16_cr10.19A_dm4A.gro.inp.yaml
   configS_SDS_mi41_ball_nmr80_lr16_cr10.19A_dm4A.gro.log
   configS_SDS_mi41_ball_nmr80_lr16_cr10.19A_dm4A.gro.yaml
   configS_SDS_mi41_ring_lr15_cr11.94A.gro
   configS_SDS_mi41_ring_lr15_cr11.94A.gro.inp.yaml
   configS_SDS_mi41_ring_lr15_cr11.94A.gro.log
   configS_SDS_mi41_ring_lr15_cr11.94A.gro.yaml
   configS_SDS_mi41_ves_nmr654_lr16_cr12.73A.gro
   configS_SDS_mi41_ves_nmr654_lr16_cr12.73A.gro.inp.yaml
   configS_SDS_mi41_ves_nmr654_lr16_cr12.73A.gro.log
   configS_SDS_mi41_ves_nmr654_lr16_cr12.73A.gro.yaml
   configS_SDS_mi41_ves_nmr654_lr16_cr12.73A_rev.gro
   configS_SDS_mi41_ves_nmr654_lr16_cr12.73A_rev.gro.inp.yaml
   configS_SDS_mi41_ves_nmr654_lr16_cr12.73A_rev.gro.log
   configS_SDS_mi41_ves_nmr654_lr16_cr12.73A_rev.gro.yaml
   configS_SDS_ring_lr15_cr11.94A_rev.gro
   configS_SDS_ring_lr15_cr11.94A_rev.gro.inp.yaml
   configS_SDS_ring_lr15_cr11.94A_rev.gro.log
   configS_SDS_ring_lr15_cr11.94A_rev.gro.yaml
   configS_SDS_rod_nmr208_lr15_cr11.94A_nt10.gro
   configS_SDS_rod_nmr208_lr15_cr11.94A_nt10.gro.inp.yaml
   configS_SDS_rod_nmr208_lr15_cr11.94A_nt10.gro.log
   configS_SDS_rod_nmr208_lr15_cr11.94A_nt10.gro.yaml
   shape_SDS_rod_l15_nt10.log

5. Staged equilibration for a 'ball'
------------------------------------

In the following exercise we will briefly equilibrate a small SDS micelle ('ball') in aqueous solution and perform analyses of

- radius of gyration of the micelle

- water content inside the micelle

- mass densities and scattering-length-densities calculation

Now switch to SDS_Tutorial_2.ipynb
----------------------------------
