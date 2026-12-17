SDS - SodiumDodecylSulphate (part 2)
====================================

SDS has a positively charged headgroup (SO4-) and a hydrophobic tail of 12 hydrocarbon groups, i.e. it is an anionic 'surfactant' (*surface active agent*). SDS is commonly used as a detergent and emulsifier in cleaning products, personal care products, and in protein electrophoresis.

.. image:: images/SDS_VMD_CPK_SOminus.png
   :alt: SDS molecule

The directory (``examples/GMX_SDS_Ball``) contains exemplar inputs and outputs for the workflow in the case of pure SDS systems. The objective is to train users to perform the following tasks:

1. Generating 3D configuration for a chemical compound (molecule) based on its SMILES string

2. Arranging molecules in a planar 'ring' (disc) configuration

3. Generating a spherical micelle, or a monolayer 'ball' structure

4. Generating a spherical vesicle, or a multilayer 'ball' structure

5. Generating a cylindrical stack, or a monolayer 'rod' topped with hemispherical caps

**5. Preparing and running equilibration simulation and and post-simulation analyses for a micelle**

Directory structure
-------------------

``ref-equil*`` - reference files for equilibration runs to compare with

``ref-equil*/toppar`` - Gromacs-formatted files that define topologies (e.g. ``<species>.itp``), force-fields (e.g. ``forcefield.itp``) and MD simulation parameters (e.g. ``equil*.mdp``), but also seeding coordinate files for ionic species (e.g. ``single_ion*.gro``).

``usr-*`` - directories where user can store their outputs and execute short equilibration runs

NOTE: During in-person Tutorial sessions we will be working in ``ref-equil*`` subdirectories, to be able to use the MD simulation results obtained beforehand and perform analyses on them!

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

Before proceeding any further, ensure that the current directory path ends with ``shapespyer/examples/GMX_SDS_Ball``:

.. code-block:: ipython3

   !pwd
   !echo
   # uncomment the following command if `pwd` finishes with `examples`
   # comment out the following command if `pwd` finishes with `SDS`
   #%cd SDS
   #
   # list the contents of current directory
   !ls

.. code-block:: text

   /home/user/shapespyer/examples/GMX_SDS_Ball

   inp		 ref-equil-ball		SDS_Tutorial_1w.ipynb
   input-dump.yaml  ref-equil-ball.tar.xz	SDS_Tutorial_2w.ipynb
   jnbooks.tar.xz	 ref-out		SDS_Tutorials_nbooksW.tgz
   Jnbs0		 SDS_Tutorial_1w.html	usr-out

A few sample coordinate files are provided (in Gromacs format) as well as an ``.sml`` file containing two alternative representations of SDS in SMILES format. The latter can be used as input for ``shape`` script to generate a 3D configuration of the SDS molecule of *idealised* chemical geometry (see below).

One can check the contents of, say, ``inp/SDS-single1.gro`` (change the file name on the command below to see the contents of the ``.pdb`` file):

5. Staged equilibration for a 'ball'
------------------------------------

In the following exercise we will briefly equilibrate a small SDS micelle ('ball') in aqueous solution and perform analyses of

- radius of gyration of the micelle

- water content inside the micelle

- mass densities and scattering-length-densities calculation

By doing so we will be able to judge about the efficiency of the equilibration process in terms of the molecular structure and the solvation patterns.

IMPORTANT
---------

Before proceeding further, unpack the reference data from the archive file (if not done before):
------------------------------------------------------------------------------------------------

``$ tar -xvJf ref-equil-ball.tar.xz``

Do it in the terminal window! But first make sure that you are in examples/SDS/.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

5.1 Using position restraints to 'support' the initial structure
----------------------------------------------------------------

Since the initial micelle structure obtained above is, evidently, far from optimum (being rather sparse and spread), one has to make sure that it does not get appart due to initially unbalanced internal forces and strong interactions with solvent (water) molecules which will be inserted in the system at randomised positions. To this end, a few initial stages during equilibration will employ a biasing mechanism with *restraints on atom positions* to effectively restrict the diffusion of a chosen set of molecules (SDS) to within a spherical region around the origin, i.e. the center of the simulation box where the micelle's center of mass is placed initially.

The specs for 'position restraints' are given at the end of the force-field file for SDS species (``ref-equil-ball/toppar/SDS.itp``):

.. code-block:: text

   #ifdef POSRES

   [ position_restraints ]

   ;atom p.form geom. radius f.constant (defined in .mdp)

       1     2    1   2.0   POSRES_FC_LIP

   #endif

In this case the position restraining potential is applied atom-wise to 'S' atoms on SDS molecules and has a spherically symmetric 'flat-bottom' form where a harmonic restraining force only acts on an atom if it is found too far away from its *reference position*, i.e. outside of a sphere of the user-defined radius (2.0 nm). The reference positions for all affected atoms are specified in a separate file: ``ref-equil-ball/SDS62-NAT62-wTIP3-prest.gro``, in our case all being placed in the center of the simulation box, i.e. coinciding with the center of the micelle. The restraints are activated in the simulation control ``.mdp`` file. For example, check the first line in ``ref-equil-ball/toppar/equil1.mdp``:

.. code-block:: text

   define = -DPOSRES -DPOSRES_FC_LIP=200.0

The user is advised to refer to the `Gromacs documentation <https://manual.gromacs.org/current/reference-manual/functions/restraints.html>`__ for more details.

**NOTE:** During the equilibration process the restraining forces are made progressively weaker by halving the force constant (POSRES_FC_LIP) for each consecutive stage, so that no restraints are applied at the final (5-th) stage:

.. code-block:: ipython3

   !grep DPOSRES ref-equil-ball/toppar/equil?.mdp

.. code-block:: text

   ref-equil-ball/toppar/equil0.mdp:;define                  = -DPOSRES -DPOSRES_FC_LIP=1000.0
   ref-equil-ball/toppar/equil1.mdp:define                  = -DPOSRES -DPOSRES_FC_LIP=200.0
   ref-equil-ball/toppar/equil2.mdp:define                  = -DPOSRES -DPOSRES_FC_LIP=100.0
   ref-equil-ball/toppar/equil3.mdp:define                  = -DPOSRES -DPOSRES_FC_LIP=50.0
   ref-equil-ball/toppar/equil4.mdp:define                  = -DPOSRES -DPOSRES_FC_LIP=20.0

5.2 Setting up the system
-------------------------

To start with, we are going to use the earlier generated micelle (``ball``) structure that is found in directory ``usr-out`` (see SDS_Tutorial1) to seed an equilibration simulation: ``usr-out/configS_SDS_mi41_ball_nmr80_lr16_dm4A.gro``.

**NOTE:** One needs to create a new directory (``usr-ball``) where the necessary data will be copied and simulation will be done.

.. code-block:: ipython3

   !ls usr-out/configS_SDS_mi41_ball_*.gro

.. code-block:: text

   usr-out/configS_SDS_mi41_ball_nmf90_dm4A.gro
   usr-out/configS_SDS_mi41_ball_nmr80_lr16_dm4A.gro

.. code-block:: ipython3

   !mkdir usr-ball
   !cp usr-out/configS_SDS_mi41_ball_nmr80_lr16_dm4A.gro usr-ball/SDS80.gro
   !ls usr-ball

.. code-block:: text

   SDS80.gro

In order to set up staged equilibration one needs, first, to collect the force-field and topology files for each component of the system. For this example all the necessary ``.itp`` files are provided in ``ref-equil-ball/toppar``:

.. code-block:: ipython3

   !ls ref-equil-ball/toppar/*itp

.. code-block:: text

   ref-equil-ball/toppar/BRA.itp	 ref-equil-ball/toppar/forcefield.itp
   ref-equil-ball/toppar/CLA.itp	 ref-equil-ball/toppar/NAT.itp
   ref-equil-ball/toppar/CTA10.itp  ref-equil-ball/toppar/SDS.itp
   ref-equil-ball/toppar/CTA.itp	 ref-equil-ball/toppar/TIP3.itp

Additionally, for ionic species such as sodium (NAT) and chloride (CLA) ions ``.gro`` files with coordinates are also necessary:

.. code-block:: ipython3

   !ls ref-equil-ball/toppar/*gro

.. code-block:: text

   ref-equil-ball/toppar/single-ionBRA.gro
   ref-equil-ball/toppar/single-ionCLA.gro
   ref-equil-ball/toppar/single-ionNAT.gro

User can merely copy the contents of ``ref-equil-ball/toppar`` and then change to directory ``usr-ball``:

.. code-block:: ipython3

   !cp -r ref-equil-ball/toppar usr-ball/
   %cd usr-ball
   !ls toppar

.. code-block:: text

   /home/user/shapespyer/examples/GMX_SDS_Ball/usr-ball
   BRA.itp    equil0.mdp  equil4.mdp      NAT.itp		  single-ionNAT.gro
   CLA.itp    equil1.mdp  equil5.mdp      SDS.itp		  TIP3.itp
   CTA10.itp  equil2.mdp  equil6.mdp      single-ionBRA.gro
   CTA.itp    equil3.mdp  forcefield.itp  single-ionCLA.gro

Now we are ready to prepare the solvated SDS system. For guidance on the usage of the script, check its 'help':

.. code-block:: ipython3

   !gmx-setup-equil --help

.. code-block:: text

   ///////////////////////////////////////////////////////////////////////////////////
   //                                                                               //
   //   Workflow for running Gromacs MD jobs for complex multicomponent systems     //
   //   by Dr Andrey Brukhno (c) 2020-2023, Daresbury Laboratory, SCD, STFC, UKRI   //
   //                                                                               //
   ///////////////////////////////////////////////////////////////////////////////////

   - The script generates Gromacs inputs based on initial configuration file -

   =============
    Main usage: 
   =============

   > gmx-setup-equil -h
   > gmx-setup-equil --help
   > gmx-setup-equil <config_name> <solute_name> <solute_atoms> [c-ion_name] [salt_pairs [salt_ion1 salt_ion2]]

   -----------------------
    mandatory parameters:
   -----------------------
    config_name  - the initial configuration file name (must be found in the current directory)
    solute_name  - the primary solute molecule name    (must be found in the topology database)
    solute_atoms - the number of atoms per solute molecule

   ----------------------
    optional parameters:
   ----------------------
    c-ion_name   - the primary solute counterion name  (must be found in the topology database)
    salt_pairs   - the number of salt pairs to add = the number of solute molecules if -1 given
    salt_ion1    - the positive salt ion name (must be found in the topology database; def: NAT)
    salt_ion2    - the negative salt ion name (must be found in the topology database; def: CLA)

Thus, the setup with Na+ ions (counter-ions for S- atoms on SDS head groups) and water (flexible TIP3 model) can be done as follows (one can check the number of atoms per SDS molecule either in ``SDS.itp`` or ``SDS62.gro``):

.. code-block:: ipython3

   !gmx-setup-equil SDS80.gro SDS 42 NAT > gmx-setup-equil.log

.. code-block:: text

   cp: 'SDS80.gro' and 'SDS80.gro' are the same file
                     :-) GROMACS - gmx insert-molecules, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/usr-ball
   Command line:
     gmx insert-molecules -f SDS80.gro -ci ./toppar/single-ionNAT.gro -o SDS80-ions80.gro -nmol 80 -try 10

   Reading solute configuration

   WARNING: Bad box in file ./toppar/single-ionNAT.gro

   Generated a cubic box    0.000 x    0.000 x    0.000
   Initialising inter-atomic distances...
   Using random seed -1342375947
   Try 1 success (now 3361 atoms)!
   Try 3 success (now 3362 atoms)!
   Try 4 success (now 3363 atoms)!
   Try 5 success (now 3364 atoms)!
   Try 7 success (now 3365 atoms)!
   Try 8 success (now 3366 atoms)!
   Try 14 success (now 3367 atoms)!
   Try 15 success (now 3368 atoms)!
   Try 16 success (now 3369 atoms)!
   Try 17 success (now 3370 atoms)!
   Try 18 success (now 3371 atoms)!
   Try 19 success (now 3372 atoms)!
   Try 20 success (now 3373 atoms)!
   Try 21 success (now 3374 atoms)!
   Try 22 success (now 3375 atoms)!
   Try 23 success (now 3376 atoms)!
   Try 24 success (now 3377 atoms)!
   Try 26 success (now 3378 atoms)!
   Try 28 success (now 3379 atoms)!
   Try 30 success (now 3380 atoms)!
   Try 31 success (now 3381 atoms)!
   Try 32 success (now 3382 atoms)!
   Try 34 success (now 3383 atoms)!
   Try 35 success (now 3384 atoms)!
   Try 37 success (now 3385 atoms)!
   Try 39 success (now 3386 atoms)!
   Try 40 success (now 3387 atoms)!
   Try 42 success (now 3388 atoms)!
   Try 43 success (now 3389 atoms)!
   Try 44 success (now 3390 atoms)!
   Try 47 success (now 3391 atoms)!
   Try 48 success (now 3392 atoms)!
   Try 50 success (now 3393 atoms)!
   Try 52 success (now 3394 atoms)!
   Try 53 success (now 3395 atoms)!
   Try 54 success (now 3396 atoms)!
   Try 56 success (now 3397 atoms)!
   Try 57 success (now 3398 atoms)!
   Try 59 success (now 3399 atoms)!
   Try 62 success (now 3400 atoms)!
   Try 64 success (now 3401 atoms)!
   Try 66 success (now 3402 atoms)!
   Try 69 success (now 3403 atoms)!
   Try 70 success (now 3404 atoms)!
   Try 72 success (now 3405 atoms)!
   Try 77 success (now 3406 atoms)!
   Try 78 success (now 3407 atoms)!
   Try 79 success (now 3408 atoms)!
   Try 81 success (now 3409 atoms)!
   Try 83 success (now 3410 atoms)!
   Try 84 success (now 3411 atoms)!
   Try 87 success (now 3412 atoms)!
   Try 88 success (now 3413 atoms)!
   Try 89 success (now 3414 atoms)!
   Try 90 success (now 3415 atoms)!
   Try 92 success (now 3416 atoms)!
   Try 97 success (now 3417 atoms)!
   Try 99 success (now 3418 atoms)!
   Try 104 success (now 3419 atoms)!
   Try 105 success (now 3420 atoms)!
   Try 106 success (now 3421 atoms)!
   Try 107 success (now 3422 atoms)!
   Try 108 success (now 3423 atoms)!
   Try 112 success (now 3424 atoms)!
   Try 115 success (now 3425 atoms)!
   Try 117 success (now 3426 atoms)!
   Try 120 success (now 3427 atoms)!
   Try 121 success (now 3428 atoms)!
   Try 122 success (now 3429 atoms)!
   Try 123 success (now 3430 atoms)!
   Try 124 success (now 3431 atoms)!
   Try 125 success (now 3432 atoms)!
   Try 128 success (now 3433 atoms)!
   Try 129 success (now 3434 atoms)!
   Try 132 success (now 3435 atoms)!
   Try 133 success (now 3436 atoms)!
   Try 134 success (now 3437 atoms)!
   Try 136 success (now 3438 atoms)!
   Try 137 success (now 3439 atoms)!
   Try 139 success (now 3440 atoms)!

   Added 80 molecules (out of 80 requested)
   Writing generated configuration to SDS80-ions80.gro

   Output configuration contains 3440 atoms in 160 residues

   GROMACS reminds you: "Making merry out of nothing, like in refugee camp" (Gogol Bordello)

                         :-) GROMACS - gmx solvate, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/usr-ball
   Command line:
     gmx solvate -cp SDS80-ions80.gro -cs spc216.gro -o SDS80-ions80-wspce.gro

   Reading solute configuration
   Reading solvent configuration

   Initialising inter-atomic distances...
   Generating solvent configuration
   Will generate new solvent configuration of 4x4x4 boxes
   Solvent box contains 34746 atoms in 11582 residues
   Removed 4926 solvent atoms due to solvent-solvent overlap
   Removed 11493 solvent atoms due to solute-solvent overlap
   Sorting configuration
   Found 1 molecule type:
       SOL (   3 atoms):  6109 residues
   Generated solvent containing 18327 atoms in 6109 residues
   Writing generated configuration to SDS80-ions80-wspce.gro

   Output configuration contains 21767 atoms in 6269 residues
   Volume                 :     303.279 (nm^3)
   Density                :     725.412 (g/l)
   Number of solvent molecules:   6109   

   GROMACS reminds you: "Making merry out of nothing, like in refugee camp" (Gogol Bordello)

                         :-) GROMACS - gmx solvate, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/usr-ball
   Command line:
     gmx solvate -cp SDS80-NAT80-wTIP3.gro -cs spc216.gro -o SDS80-NAT80-wTIP3-wspce.gro

   Reading solute configuration
   Reading solvent configuration

   Initialising inter-atomic distances...
   Generating solvent configuration
   Will generate new solvent configuration of 4x4x4 boxes
   Solvent box contains 34746 atoms in 11582 residues
   Removed 4926 solvent atoms due to solvent-solvent overlap
   Removed 29820 solvent atoms due to solute-solvent overlap
   Sorting configuration
   Found 0 different molecule types:
   Generated solvent containing 0 atoms in 0 residues
   Writing generated configuration to SDS80-NAT80-wTIP3-wspce.gro

   Output configuration contains 21767 atoms in 6269 residues
   Volume                 :     303.279 (nm^3)
   Density                :     725.408 (g/l)
   Number of solvent molecules:      0   

   GROMACS reminds you: "They never asked me to go back over (my calculations) because when I did it, I had done my best, and it was right." (Kathrine Jonson (legendary NASA mathematician))

As a result of executing this command, a number of new files will be generated (make sure to check the contents of the topology input ``SDS80-NAT80-wTIP3.top``!):

.. code-block:: ipython3

   !ls
   !cat SDS80-NAT80-wTIP3.top

.. code-block:: text

   gmx-setup-equil.log  SDS80-NAT80-wspce.gro  SDS80-NAT80-wTIP3-wspce.gro
   SDS80.gro	     SDS80-NAT80-wTIP3.gro  SDS80-NAT80-wTIP3-wTIP3.gro
   SDS80-NAT80.gro      SDS80-NAT80-wTIP3.top  toppar
   ;
   ; Combined CHARMM FF topology file for GROMACS MD engine
   ;
   ; Generated by gmx-setup-equil script
   ; which is part of the general simulation workflow SimNavi
   ; Author: Andrey Brukhno, DL/STFC, July 2020
   ;
   ; Including the following force-field bits from the database:
   #include "./toppar/forcefield.itp"
   #include "./toppar/SDS.itp"
   #include "./toppar/NAT.itp"
   #include "./toppar/TIP3.itp"

   ; System title
   [ system ]
   SDS solution with NAT counterions

   ; System composition:
   ; species   #
   [ molecules ]
   SDS   80
   NAT   80
   TIP3   6109

Finally, before launching the equilibration runs we need to copy ``.mdp`` files from ``toppar`` to the current directory:

.. code-block:: ipython3

   !ls toppar/equil*mdp
   !for i in 0 1 2 3; do cp toppar/equil${i}.mdp SDS80-NAT80-wTIP3-eq${i}.mdp; done
   !ls *mdp

.. code-block:: text

   toppar/equil0.mdp  toppar/equil2.mdp  toppar/equil4.mdp  toppar/equil6.mdp
   toppar/equil1.mdp  toppar/equil3.mdp  toppar/equil5.mdp
   SDS80-NAT80-wTIP3-eq0.mdp  SDS80-NAT80-wTIP3-eq2.mdp
   SDS80-NAT80-wTIP3-eq1.mdp  SDS80-NAT80-wTIP3-eq3.mdp

**NOTE:** To accomplish the setup for 'position restraints', sometimes you might want to create the corresponding ``posres.gro`` file. However, in our case it will be generated automatically.

Now we have all the files necessary for the 5 stages of a short equilibration round (under one nanosecond). It is advisable, however, to backup the initial setup files to be able to restore them if necessary:

.. code-block:: ipython3

   !mkdir -v initial
   !cp * -v initial

.. code-block:: text

   mkdir: created directory 'initial'
   'gmx-setup-equil.log' -> 'initial/gmx-setup-equil.log'
   cp: -r not specified; omitting directory 'initial'
   'SDS80.gro' -> 'initial/SDS80.gro'
   'SDS80-NAT80.gro' -> 'initial/SDS80-NAT80.gro'
   'SDS80-NAT80-wspce.gro' -> 'initial/SDS80-NAT80-wspce.gro'
   'SDS80-NAT80-wTIP3-eq0.mdp' -> 'initial/SDS80-NAT80-wTIP3-eq0.mdp'
   'SDS80-NAT80-wTIP3-eq1.mdp' -> 'initial/SDS80-NAT80-wTIP3-eq1.mdp'
   'SDS80-NAT80-wTIP3-eq2.mdp' -> 'initial/SDS80-NAT80-wTIP3-eq2.mdp'
   'SDS80-NAT80-wTIP3-eq3.mdp' -> 'initial/SDS80-NAT80-wTIP3-eq3.mdp'
   'SDS80-NAT80-wTIP3.gro' -> 'initial/SDS80-NAT80-wTIP3.gro'
   'SDS80-NAT80-wTIP3.top' -> 'initial/SDS80-NAT80-wTIP3.top'
   'SDS80-NAT80-wTIP3-wspce.gro' -> 'initial/SDS80-NAT80-wTIP3-wspce.gro'
   'SDS80-NAT80-wTIP3-wTIP3.gro' -> 'initial/SDS80-NAT80-wTIP3-wTIP3.gro'
   cp: -r not specified; omitting directory 'toppar'

5.3 Launching equilibration run, plus sanity checks
---------------------------------------------------

Check ``help`` for the equilibration script:

.. code-block:: ipython3

   !gmx-equilibrate -h

.. code-block:: text

   ///////////////////////////////////////////////////////////////////////////////////
   //                                                                               //
   //   Workflow for running Gromacs MD jobs for complex multicomponent systems     //
   //   by Dr Andrey Brukhno (c) 2020-2023, Daresbury Laboratory, SCD, STFC, UKRI   //
   //                                                                               //
   ///////////////////////////////////////////////////////////////////////////////////

   - The script runs Gromacs with input based on initial .gro, .top and .mdp files -

   ============
    Main usage 
   ============

   > gmx-equilibrate -h
   > gmx-equilibrate --help
   > gmx-equilibrate [-nohup] <task_name> <stage#1> [<stage#2> <np_tot> <stage_name>]

   -----------------
    optional switch
   -----------------
    -nohup  - execute in the background, i.e. release the command-line upon launching

   ----------------------
    mandatory parameters
   ----------------------
    task_name  - the base file name excluding file extension(s)
    stage#1/#2 - the stage index or two indeces (initial and final; at least one required)

   ---------------------
    optional parameters (after exactly 3 mandatory arguments)
   ---------------------
    np_tot     - the total number of threads (combining OpenMPI and OpenMP if possible) [48]
    stage_name - generic stage suffix to add to the task_name ['eq']

   ===============
    prerequisites 
   ===============
    The following files must be found in the current directory:

    <task_name>.top
    <task_name>.gro [<task_name>-posres.gro as reference for position restraints]
    <task_name>-<stage#1>.gro or <task_name>-<stage#1>-ini.gro
    <task_name>-<stage#1>.mdp [... <task_name>-<stage#2>.mdp]

   NOTE: For applying position restraints to more than one (first) solute species in the system,
   input file 'solutes-posres.txt' must be found in the working directory, containing only 
   one line with a correctly formatted list of species, e.g. "SDS|CTA". If this file not found,
   positions restraints (if any specified in .itp and .mdp files) will only be applied to the 
   first species found in .gro (and .top) files.

Accordingly, one can launch the first 0-3 stages of equilibration on 8 parallel threads by entering the following command (which can take a while, depending on your computer power and memory resources):

gmx-equilibrate -nohup 'SDS80-NAT80-wTIP3' 0 3 8 'eq'
-----------------------------------------------------

The values ``0`` and ``3`` can be adjusted to run equilibration stages through those specified on the command line.

If starting with non-0 stage, all the previous stages are assumed to be successfully done already. One can even restart an abruptly terminated simulation, provided all the input files are still in place and a valid checkpoint file ``*.cpt`` is also present.

When a specific stage simulation is finished successfully, all the files pertaining to it are moved in ``eq#`` subdirectory (where ``#`` stands for the stage index).

IMPORTANT:
~~~~~~~~~~

The above command should only be run in the terminal window!
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For a successful run, ensure it is launched from the correct directory (shapespyer/examples/SDS/usr-ball/).
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

During in-person Tutorial sessions we will not wait until the simulation finishes!!!
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Instead we will be using the provided reference data (from ``ref-equil-ball``) that we have already unpacked earlier.

While the simulation is running, one can check if it has started successfully and still running, by entering the following command from within the **terminal window**:

top
~~~

In the output of ``top`` look for the line(s) with '**gmx**' in the last column - normally it should appear at the top of the table, as one of the currently executed programs with high priority. *If it is not found in the table, then something went wrong!*

One can also check the produced files and the progress in log files ( ``nohup,out`` and ``*.log``).

.. code-block:: ipython3

   #!pwd
   #!top
   !ls -rt

To monitor the progress of execution, enter (for example):

.. code-block:: ipython3

   !tail -n 11 nohup.out; echo

The output should provide the remaining time for the currently running stage - it will be updated each time one enters the 'tail' command.

**NOTE:** The script will iterate through the equilibration stages by running each stage in the current directory. When the simulation for a particular stage is finished, the results will be moved into a subdirectory corresponding to that stage: 'eq0' ... 'eq5'.

**NOTE:** If the simulation is terminated abnormally, the files for the failed stage are still kept in the directory where it started, so that rerunning the equilibration script starting with the last stage should be able to pick it up where it stopped. If the rerun does not go well and also stops, the user is advised to restart that stage from scratch! To do so, the user must make sure that all the initial files in the current directory are restored - check for the presence of: <basename>-eq#-ini.gro <basename>-eq#.top <basename>-eq#.mdp and remove any other files for that stage if present.

The simulation runs (with 16 threads) will take about an hour. After these are finished one should find a subdirectory tree similar to the one in the reference location ``ref-equil-ball``.

IMPORTANT
---------

Switch now to the reference directory containing the provided data from a finished simulation:
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: ipython3

   %cd ../ref-equil-ball
   !ls -rt

.. code-block:: text

   /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball
   SDS80-NAT80-wTIP3.top	      SDS80.gro				   eq0
   SDS80-NAT80-wTIP3-posres.gro  nohup.out				   eq1
   SDS80-NAT80-wTIP3.ndx	      mdout.mdp				   eq2
   SDS80-NAT80-wTIP3.gro	      input-dump.yaml			   eq3
   SDS80-NAT80-wspce.gro	      configS_SDS_ball_mi41_lr16_dm4A.gro  eq4
   SDS80-NAT80.gro		      toppar				   eq5

5.4 Post-simulation analyses
----------------------------

The first type of structure anlysis one can do is for the evolution of the radius of gyration and its components, for which the user can utilise the script called ``gmx-ana-gyration``:

.. code-block:: ipython3

   !gmx-ana-gyration -h

.. code-block:: text

   ///////////////////////////////////////////////////////////////////////////////////
   //                                                                               //
   //   Workflow for running Gromacs MD jobs for complex multicomponent systems     //
   //   by Dr Andrey Brukhno (c) 2020-2023, Daresbury Laboratory, SCD, STFC, UKRI   //
   //                                                                               //
   ///////////////////////////////////////////////////////////////////////////////////

   - Radius of gyration and its components for solute species based on .gro or .xtc files

   ============
    Main usage
   ============

   > gmx-ana-gyration -h
   > gmx-ana-gyration --help
   > gmx-ana-gyration [-nohup] [-pca] [-acf] [-dat] <task_name> [<cluster> <extension>]

   ----------------
    optional flags
   ----------------
    -nohup  - execute in the background, i.e. release the command-line upon launching

    -pca    - use principal axes for Rg components (by default no rotation is done)

    -acf    - calculate auto-correlation functions for Rg and its components
              the flag only makes sense with trajectory files, e.g. .xtc or .trr
              NOTE: the flag also invokes the '-pca' flag (as per 'gmx gyrate')

    -dat    - use pure text format .dat for the data instead of default .xvg format

   ---------------------
    mandatory parameter
   ---------------------
    task_name  - the base file name excluding file extension(s)

   ---------------------
    optional parameters
   ---------------------
    cluster    - solute name(s) or group forming a cluster (comma-delimited) as per .ndx file
    extension  - input file extension: 'gro', 'xtc', or 'trr' {default: 'xtc'}

   ===============
    prerequisites 
   ===============
    The following files must be found in the current directory:

    <task_name>.tpr
    <task_name>.ndx (where <cluster> must be found)
    <task_name>.<extension>

   ----------
    Examples
   ----------
   1. Calculating Rg and its components in the input file frame:
      gmx-ana-gyration SDS62-NAT62-wTIP3-eq1 2 gro

   2. Calculating Rg, its principal components and ACF's evolution over a trajectory:
      gmx-ana-gyration -acf SDS62-NAT62-wTIP3-eq4 SDS xtc

In order to use it on the results from a particular simulation stage, one has to switch to the corresponding subdirectory, for example:

.. code-block:: ipython3

   #!pwd
   %cd eq0
   !gmx-ana-gyration SDS80-NAT80-wTIP3-eq0 2 gro &> SDS80-NAT80-wTIP3-eq0_ana_gyr.log
   !rm "#"*
   !ls
   %cd ..

.. code-block:: text

   ana0
   ana-solution_eq0_Rc_3.3nm.log
   config_TIP3_Rc_3.3nm.gro
   SDS80-NAT80-wTIP3-eq0_ana_gyr.log
   SDS80-NAT80-wTIP3-eq0.box
   SDS80-NAT80-wTIP3-eq0-CC-PBC.gro
   SDS80-NAT80-wTIP3-eq0-CC-PBC-gro_GyrRXYZ.xvg
   SDS80-NAT80-wTIP3-eq0-CC-PBC_noW.pdb
   SDS80-NAT80-wTIP3-eq0.edr
   SDS80-NAT80-wTIP3-eq0.gro
   SDS80-NAT80-wTIP3-eq0-grompp.log
   SDS80-NAT80-wTIP3-eq0-ini.gro
   SDS80-NAT80-wTIP3-eq0.log
   SDS80-NAT80-wTIP3-eq0.mdp
   SDS80-NAT80-wTIP3-eq0.ndx
   SDS80-NAT80-wTIP3-eq0_noW_H2O_Qlog0.5.dat
   SDS80-NAT80-wTIP3-eq0_TIP3_Rc_1.0nm.gro
   SDS80-NAT80-wTIP3-eq0.top
   SDS80-NAT80-wTIP3-eq0.tpr

**NOTE:** The second argument for the script specifies the index of the species to be analysed as defined in the Gromacs index file (``.ndx``). In most cases solute has index 2 (after [System] and [Other]), which is the default value assumed by the script.

**NOTE:** The third argument can be either ``gro``, ``xtc`` or ``trr``. Evidently, only one configuration is analysed with ``gro`` format while the entire simulation trajectory is taken as input in the latter two cases.

Another helper script called ``gmx-ana-gyration-dirs`` automates this analysis by rolling over all the stages (``eq?`` subdirectories), which will take some time of course:

.. code-block:: ipython3

   !gmx-ana-gyration-dirs -h

.. code-block:: text

   ///////////////////////////////////////////////////////////////////////////////////
   //                                                                               //
   //   Workflow for running Gromacs MD jobs for complex multicomponent systems     //
   //   by Dr Andrey Brukhno (c) 2020-2023, Daresbury Laboratory, SCD, STFC, UKRI   //
   //                                                                               //
   ///////////////////////////////////////////////////////////////////////////////////

   - Radius of gyration and its components for solute species based on .gro or .xtc files
   - Going through directories matching a given pattern

   ============
    Main usage
   ============

   > gmx-ana-gyration-dirs -h
   > gmx-ana-gyration-dirs --help
   > gmx-ana-gyration-dirs [-nohup] [-pca] [-acf] <dir_pattern> <task_name> [<cluster> <extension>]

   ----------------
    optional flags
   ----------------
    -nohup  - execute in the background, i.e. release the command-line upon launching

    -pca    - use principal axes for Rg components (by default no rotation is done)

    -acf    - calculate auto-correlation functions for Rg and its components
              the flag only makes sense with trajectory files, e.g. .xtc or .trr
              NOTE: the flag also invokes the '-pca' flag (as per 'gmx gyrate')

    -dat    - use pure text format .dat for the data instead of default .xvg format

   ----------------------
    mandatory parameters
   ----------------------
    dir_pattern  - pattern to match for the directories to go through
    task_name    - the base file name excluding file extension(s)

   ---------------------
    optional parameters
   ---------------------
    cluster    - solute name(s) or group forming a cluster (comma-delimited) as per .ndx file
    extension  - input file extension: 'gro', 'xtc', or 'trr' {default: 'xtc'}

   ===============
    prerequisites 
   ===============
    The following files must be found in each of the matching directories (<dir>):

    <task_name>-<dir>.tpr
    <task_name>-<dir>.ndx (where <cluster> must be found)
    <task_name>-<dir>.<extension>

   ----------
    Examples
   ----------
   1. Calculating Rg and its components in the input file frame:
      gmx-ana-gyration-dirs 'eq?' SDS62-NAT62-wTIP3 2 gro

   2. Calculating Rg, its principal components and ACF's evolution over a trajectory:
      gmx-ana-gyration-dirs -acf 'eq*' SDS62-NAT62-wTIP3 SDS xtc

As the help page suggests, the script will go through all subdirectories matching the given pattern and call for ``gmx-ana-gyration``. But, before launching it, change to ``..`` (the 'ball' equilibration directory).

As a result of running the script over all the subdirs ``eq?`` (below), we find the following two files generated in each of the subdirectories:

.. code-block:: text

   SDS62-NAT62-wTIP3-eq?-GyrRXYZ.xvg
    - the radius of gyration data and its X,Y,Z components

   SDS62-NAT62-wTIP3-eq?-GyrRXYZ-PCA.xvg
    - the corresponding 
   principal component analysis
    (PCA) data

.. code-block:: ipython3

   #%cd ../
   !gmx-ana-gyration-dirs 'eq?' SDS80-NAT80-wTIP3 SDS gro > SDS80-NAT80-wTIP3-eq06_ana_gyr_dirs.log
   !rm eq?/"#"*
   !ls eq?/*GyrRXYZ.*

.. code-block:: text

                          :-) GROMACS - gmx gyrate, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq0
   Command line:
     gmx gyrate -f SDS80-NAT80-wTIP3-eq0-CC-PBC.gro -s SDS80-NAT80-wTIP3-eq0.tpr -n SDS80-NAT80-wTIP3-eq0.ndx -o SDS80-NAT80-wTIP3-eq0-CC-PBC-gro_GyrRXYZ.xvg

   Reading file SDS80-NAT80-wTIP3-eq0.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq0.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Reading frame       0 time    0.000   
   Back Off! I just backed up SDS80-NAT80-wTIP3-eq0-CC-PBC-gro_GyrRXYZ.xvg to ./#SDS80-NAT80-wTIP3-eq0-CC-PBC-gro_GyrRXYZ.xvg.1#
   Last frame          0 time    0.000   

   GROMACS reminds you: "Come and play on the hospital roof, I got something that's yours" (Sherlock)

                         :-) GROMACS - gmx trjconv, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq1
   Command line:
     gmx trjconv -f SDS80-NAT80-wTIP3-eq1.gro -o SDS80-NAT80-wTIP3-eq1-CC.gro -s SDS80-NAT80-wTIP3-eq1.tpr -n SDS80-NAT80-wTIP3-eq1.ndx -pbc cluster -center

   Will write gro: Coordinate file in Gromos-87 format
   Reading file SDS80-NAT80-wTIP3-eq1.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq1.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Reading frame       0 time    0.000   
   Precision of SDS80-NAT80-wTIP3-eq1.gro is 0.001 (nm)
   Last frame          0 time    0.000   
    ->  frame      0 time    0.000      
   Last written: frame      0 time    0.000

   GROMACS reminds you: "Come and play on the hospital roof, I got something that's yours" (Sherlock)

                         :-) GROMACS - gmx trjconv, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq1
   Command line:
     gmx trjconv -f SDS80-NAT80-wTIP3-eq1-CC.gro -o SDS80-NAT80-wTIP3-eq1-CC-PBC.gro -s SDS80-NAT80-wTIP3-eq1.tpr -n SDS80-NAT80-wTIP3-eq1.ndx -pbc mol

   Will write gro: Coordinate file in Gromos-87 format
   Reading file SDS80-NAT80-wTIP3-eq1.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq1.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Reading frame       0 time    0.000   
   Precision of SDS80-NAT80-wTIP3-eq1-CC.gro is 0.001 (nm)
   Last frame          0 time    0.000   
    ->  frame      0 time    0.000      
   Last written: frame      0 time    0.000

   GROMACS reminds you: "Come and play on the hospital roof, I got something that's yours" (Sherlock)

                          :-) GROMACS - gmx gyrate, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq1
   Command line:
     gmx gyrate -f SDS80-NAT80-wTIP3-eq1-CC-PBC.gro -s SDS80-NAT80-wTIP3-eq1.tpr -n SDS80-NAT80-wTIP3-eq1.ndx -o SDS80-NAT80-wTIP3-eq1-CC-PBC-gro_GyrRXYZ.xvg

   Reading file SDS80-NAT80-wTIP3-eq1.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq1.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Last frame          0 time    0.000   

   GROMACS reminds you: "Come and play on the hospital roof, I got something that's yours" (Sherlock)

                         :-) GROMACS - gmx trjconv, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq2
   Command line:
     gmx trjconv -f SDS80-NAT80-wTIP3-eq2.gro -o SDS80-NAT80-wTIP3-eq2-CC.gro -s SDS80-NAT80-wTIP3-eq2.tpr -n SDS80-NAT80-wTIP3-eq2.ndx -pbc cluster -center

   Will write gro: Coordinate file in Gromos-87 format
   Reading file SDS80-NAT80-wTIP3-eq2.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq2.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Reading frame       0 time    0.000   
   Precision of SDS80-NAT80-wTIP3-eq2.gro is 0.001 (nm)
   Last frame          0 time    0.000   
    ->  frame      0 time    0.000      
   Last written: frame      0 time    0.000

   GROMACS reminds you: "Come and play on the hospital roof, I got something that's yours" (Sherlock)

                         :-) GROMACS - gmx trjconv, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq2
   Command line:
     gmx trjconv -f SDS80-NAT80-wTIP3-eq2-CC.gro -o SDS80-NAT80-wTIP3-eq2-CC-PBC.gro -s SDS80-NAT80-wTIP3-eq2.tpr -n SDS80-NAT80-wTIP3-eq2.ndx -pbc mol

   Will write gro: Coordinate file in Gromos-87 format
   Reading file SDS80-NAT80-wTIP3-eq2.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq2.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Reading frame       0 time    0.000   
   Precision of SDS80-NAT80-wTIP3-eq2-CC.gro is 0.001 (nm)
   Last frame          0 time    0.000   
    ->  frame      0 time    0.000      
   Last written: frame      0 time    0.000

   GROMACS reminds you: "Come and play on the hospital roof, I got something that's yours" (Sherlock)

                          :-) GROMACS - gmx gyrate, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq2
   Command line:
     gmx gyrate -f SDS80-NAT80-wTIP3-eq2-CC-PBC.gro -s SDS80-NAT80-wTIP3-eq2.tpr -n SDS80-NAT80-wTIP3-eq2.ndx -o SDS80-NAT80-wTIP3-eq2-CC-PBC-gro_GyrRXYZ.xvg

   Reading file SDS80-NAT80-wTIP3-eq2.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq2.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Last frame          0 time    0.000   

   GROMACS reminds you: "Come and play on the hospital roof, I got something that's yours" (Sherlock)

                         :-) GROMACS - gmx trjconv, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq3
   Command line:
     gmx trjconv -f SDS80-NAT80-wTIP3-eq3.gro -o SDS80-NAT80-wTIP3-eq3-CC.gro -s SDS80-NAT80-wTIP3-eq3.tpr -n SDS80-NAT80-wTIP3-eq3.ndx -pbc cluster -center

   Will write gro: Coordinate file in Gromos-87 format
   Reading file SDS80-NAT80-wTIP3-eq3.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq3.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Reading frame       0 time    0.000   
   Precision of SDS80-NAT80-wTIP3-eq3.gro is 0.001 (nm)
   Last frame          0 time    0.000   
    ->  frame      0 time    0.000      
   Last written: frame      0 time    0.000

   GROMACS reminds you: "I don't want to achieve immortality through my work... I want to achieve it through not dying!" (Woody Allen)

                         :-) GROMACS - gmx trjconv, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq3
   Command line:
     gmx trjconv -f SDS80-NAT80-wTIP3-eq3-CC.gro -o SDS80-NAT80-wTIP3-eq3-CC-PBC.gro -s SDS80-NAT80-wTIP3-eq3.tpr -n SDS80-NAT80-wTIP3-eq3.ndx -pbc mol

   Will write gro: Coordinate file in Gromos-87 format
   Reading file SDS80-NAT80-wTIP3-eq3.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq3.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Reading frame       0 time    0.000   
   Precision of SDS80-NAT80-wTIP3-eq3-CC.gro is 0.001 (nm)
   Last frame          0 time    0.000   
    ->  frame      0 time    0.000      
   Last written: frame      0 time    0.000

   GROMACS reminds you: "I don't want to achieve immortality through my work... I want to achieve it through not dying!" (Woody Allen)

                          :-) GROMACS - gmx gyrate, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq3
   Command line:
     gmx gyrate -f SDS80-NAT80-wTIP3-eq3-CC-PBC.gro -s SDS80-NAT80-wTIP3-eq3.tpr -n SDS80-NAT80-wTIP3-eq3.ndx -o SDS80-NAT80-wTIP3-eq3-CC-PBC-gro_GyrRXYZ.xvg

   Reading file SDS80-NAT80-wTIP3-eq3.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq3.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Last frame          0 time    0.000   

   GROMACS reminds you: "I don't want to achieve immortality through my work... I want to achieve it through not dying!" (Woody Allen)

                         :-) GROMACS - gmx trjconv, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq4
   Command line:
     gmx trjconv -f SDS80-NAT80-wTIP3-eq4.gro -o SDS80-NAT80-wTIP3-eq4-CC.gro -s SDS80-NAT80-wTIP3-eq4.tpr -n SDS80-NAT80-wTIP3-eq4.ndx -pbc cluster -center

   Will write gro: Coordinate file in Gromos-87 format
   Reading file SDS80-NAT80-wTIP3-eq4.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq4.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Reading frame       0 time    0.000   
   Precision of SDS80-NAT80-wTIP3-eq4.gro is 0.001 (nm)
   Last frame          0 time    0.000   
    ->  frame      0 time    0.000      
   Last written: frame      0 time    0.000

   GROMACS reminds you: "I don't want to achieve immortality through my work... I want to achieve it through not dying!" (Woody Allen)

                         :-) GROMACS - gmx trjconv, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq4
   Command line:
     gmx trjconv -f SDS80-NAT80-wTIP3-eq4-CC.gro -o SDS80-NAT80-wTIP3-eq4-CC-PBC.gro -s SDS80-NAT80-wTIP3-eq4.tpr -n SDS80-NAT80-wTIP3-eq4.ndx -pbc mol

   Will write gro: Coordinate file in Gromos-87 format
   Reading file SDS80-NAT80-wTIP3-eq4.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq4.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Reading frame       0 time    0.000   
   Precision of SDS80-NAT80-wTIP3-eq4-CC.gro is 0.001 (nm)
   Last frame          0 time    0.000   
    ->  frame      0 time    0.000      
   Last written: frame      0 time    0.000

   GROMACS reminds you: "I don't want to achieve immortality through my work... I want to achieve it through not dying!" (Woody Allen)

                          :-) GROMACS - gmx gyrate, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq4
   Command line:
     gmx gyrate -f SDS80-NAT80-wTIP3-eq4-CC-PBC.gro -s SDS80-NAT80-wTIP3-eq4.tpr -n SDS80-NAT80-wTIP3-eq4.ndx -o SDS80-NAT80-wTIP3-eq4-CC-PBC-gro_GyrRXYZ.xvg

   Reading file SDS80-NAT80-wTIP3-eq4.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq4.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Last frame          0 time    0.000   

   GROMACS reminds you: "I don't want to achieve immortality through my work... I want to achieve it through not dying!" (Woody Allen)

                         :-) GROMACS - gmx trjconv, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq5
   Command line:
     gmx trjconv -f SDS80-NAT80-wTIP3-eq5.gro -o SDS80-NAT80-wTIP3-eq5-CC.gro -s SDS80-NAT80-wTIP3-eq5.tpr -n SDS80-NAT80-wTIP3-eq5.ndx -pbc cluster -center

   Will write gro: Coordinate file in Gromos-87 format
   Reading file SDS80-NAT80-wTIP3-eq5.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq5.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Reading frame       0 time    0.000   
   Precision of SDS80-NAT80-wTIP3-eq5.gro is 0.001 (nm)
   Last frame          0 time    0.000   
    ->  frame      0 time    0.000      
   Last written: frame      0 time    0.000

   GROMACS reminds you: "I don't want to achieve immortality through my work... I want to achieve it through not dying!" (Woody Allen)

                         :-) GROMACS - gmx trjconv, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq5
   Command line:
     gmx trjconv -f SDS80-NAT80-wTIP3-eq5-CC.gro -o SDS80-NAT80-wTIP3-eq5-CC-PBC.gro -s SDS80-NAT80-wTIP3-eq5.tpr -n SDS80-NAT80-wTIP3-eq5.ndx -pbc mol

   Will write gro: Coordinate file in Gromos-87 format
   Reading file SDS80-NAT80-wTIP3-eq5.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq5.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Reading frame       0 time    0.000   
   Precision of SDS80-NAT80-wTIP3-eq5-CC.gro is 0.001 (nm)
   Last frame          0 time    0.000   
    ->  frame      0 time    0.000      
   Last written: frame      0 time    0.000

   GROMACS reminds you: "I don't want to achieve immortality through my work... I want to achieve it through not dying!" (Woody Allen)

                          :-) GROMACS - gmx gyrate, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq5
   Command line:
     gmx gyrate -f SDS80-NAT80-wTIP3-eq5-CC-PBC.gro -s SDS80-NAT80-wTIP3-eq5.tpr -n SDS80-NAT80-wTIP3-eq5.ndx -o SDS80-NAT80-wTIP3-eq5-CC-PBC-gro_GyrRXYZ.xvg

   Reading file SDS80-NAT80-wTIP3-eq5.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq5.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Last frame          0 time    0.000   

   GROMACS reminds you: "I don't want to achieve immortality through my work... I want to achieve it through not dying!" (Woody Allen)

   eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC-gro_GyrRXYZ.xvg
   eq1/SDS80-NAT80-wTIP3-eq1-CC-PBC-gro_GyrRXYZ.xvg
   eq2/SDS80-NAT80-wTIP3-eq2-CC-PBC-gro_GyrRXYZ.xvg
   eq3/SDS80-NAT80-wTIP3-eq3-CC-PBC-gro_GyrRXYZ.xvg
   eq4/SDS80-NAT80-wTIP3-eq4-CC-PBC-gro_GyrRXYZ.xvg
   eq5/SDS80-NAT80-wTIP3-eq5-CC-PBC-gro_GyrRXYZ.xvg

Wait for the opertaion to finish! -- Watch out for the *asterisk* (star symbol) next to the above code block to turn into a *number*.

The files can be directly opened and processed in Grace (xmgrace) plotting software, or using Matplotlib. The radius of gyration evolution through the final configurations from each of the equilibration stages is illustrated below.

.. code-block:: ipython3

   eq0 = np.loadtxt("eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC-gro_GyrRXYZ.xvg", comments=("@", "#") ,unpack=True)
   eq1 = np.loadtxt("eq1/SDS80-NAT80-wTIP3-eq1-CC-PBC-gro_GyrRXYZ.xvg", comments=("@", "#") ,unpack=True)
   eq2 = np.loadtxt("eq2/SDS80-NAT80-wTIP3-eq2-CC-PBC-gro_GyrRXYZ.xvg", comments=("@", "#") ,unpack=True)
   eq3 = np.loadtxt("eq3/SDS80-NAT80-wTIP3-eq3-CC-PBC-gro_GyrRXYZ.xvg", comments=("@", "#") ,unpack=True)
   eq4 = np.loadtxt("eq4/SDS80-NAT80-wTIP3-eq4-CC-PBC-gro_GyrRXYZ.xvg", comments=("@", "#") ,unpack=True)
   eq5 = np.loadtxt("eq5/SDS80-NAT80-wTIP3-eq5-CC-PBC-gro_GyrRXYZ.xvg", comments=("@", "#") ,unpack=True)
   #eq6 = np.loadtxt("eq6/SDS80-NAT80-wTIP3-eq6-CC-PBC-gro_GyrRXYZ.xvg", comments=("@", "#") ,unpack=True)

   #x = [0, 1, 2, 3, 4, 5, 6]
   x = [0, 1, 2, 3, 4, 5]

   plt.figure(figsize=(8,6))

   for i in range(1, len(eq0)):
   #    y = [eq0[i], eq1[i], eq2[i], eq3[i], eq4[i], eq5[i], eq6[i]]
       y = [eq0[i], eq1[i], eq2[i], eq3[i], eq4[i], eq5[i]]
       plt.plot(x, y, '.-')

   plt.title("Radius of gyration and its components around X,Y,Z axes \n SDS micelle of 80 molecules at the origin", size=12)
   plt.xlabel("Equilibration Stage")
   plt.show()

.. image:: images/GMX_SDS_Ball_Tutorial_2w_output_01.png
   :alt: No description has been provided for this image

Now we will run this same analysis but with respect to the ``principal component axes`` (PCA):

.. code-block:: ipython3

   !gmx-ana-gyration-dirs -pca 'eq?' SDS80-NAT80-wTIP3 SDS gro > SDS80-NAT80-wTIP3-eq06_ana_pca_dirs.log
   !rm eq?/"#"*
   !ls eq?/*GyrRXYZ-PCA*

.. code-block:: text

                          :-) GROMACS - gmx gyrate, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq0
   Command line:
     gmx gyrate -p -f SDS80-NAT80-wTIP3-eq0-CC-PBC.gro -s SDS80-NAT80-wTIP3-eq0.tpr -n SDS80-NAT80-wTIP3-eq0.ndx -o SDS80-NAT80-wTIP3-eq0-CC-PBC-gro_GyrRXYZ-PCA.xvg

   Reading file SDS80-NAT80-wTIP3-eq0.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq0.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Last frame          0 time    0.000   

   GROMACS reminds you: "Trying is the first step towards failure." (Homer Simpson)

                          :-) GROMACS - gmx gyrate, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq1
   Command line:
     gmx gyrate -p -f SDS80-NAT80-wTIP3-eq1-CC-PBC.gro -s SDS80-NAT80-wTIP3-eq1.tpr -n SDS80-NAT80-wTIP3-eq1.ndx -o SDS80-NAT80-wTIP3-eq1-CC-PBC-gro_GyrRXYZ-PCA.xvg

   Reading file SDS80-NAT80-wTIP3-eq1.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq1.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Last frame          0 time    0.000   

   GROMACS reminds you: "Trying is the first step towards failure." (Homer Simpson)

                          :-) GROMACS - gmx gyrate, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq2
   Command line:
     gmx gyrate -p -f SDS80-NAT80-wTIP3-eq2-CC-PBC.gro -s SDS80-NAT80-wTIP3-eq2.tpr -n SDS80-NAT80-wTIP3-eq2.ndx -o SDS80-NAT80-wTIP3-eq2-CC-PBC-gro_GyrRXYZ-PCA.xvg

   Reading file SDS80-NAT80-wTIP3-eq2.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq2.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Last frame          0 time    0.000   

   GROMACS reminds you: "Trying is the first step towards failure." (Homer Simpson)

                          :-) GROMACS - gmx gyrate, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq3
   Command line:
     gmx gyrate -p -f SDS80-NAT80-wTIP3-eq3-CC-PBC.gro -s SDS80-NAT80-wTIP3-eq3.tpr -n SDS80-NAT80-wTIP3-eq3.ndx -o SDS80-NAT80-wTIP3-eq3-CC-PBC-gro_GyrRXYZ-PCA.xvg

   Reading file SDS80-NAT80-wTIP3-eq3.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq3.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Last frame          0 time    0.000   

   GROMACS reminds you: "Trying is the first step towards failure." (Homer Simpson)

                          :-) GROMACS - gmx gyrate, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq4
   Command line:
     gmx gyrate -p -f SDS80-NAT80-wTIP3-eq4-CC-PBC.gro -s SDS80-NAT80-wTIP3-eq4.tpr -n SDS80-NAT80-wTIP3-eq4.ndx -o SDS80-NAT80-wTIP3-eq4-CC-PBC-gro_GyrRXYZ-PCA.xvg

   Reading file SDS80-NAT80-wTIP3-eq4.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq4.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Last frame          0 time    0.000   

   GROMACS reminds you: "Trying is the first step towards failure." (Homer Simpson)

                          :-) GROMACS - gmx gyrate, 2023 (-:

   Executable:   /usr/local/gromacs/bin/gmx
   Data prefix:  /usr/local/gromacs
   Working dir:  /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq5
   Command line:
     gmx gyrate -p -f SDS80-NAT80-wTIP3-eq5-CC-PBC.gro -s SDS80-NAT80-wTIP3-eq5.tpr -n SDS80-NAT80-wTIP3-eq5.ndx -o SDS80-NAT80-wTIP3-eq5-CC-PBC-gro_GyrRXYZ-PCA.xvg

   Reading file SDS80-NAT80-wTIP3-eq5.tpr, VERSION 2021.2 (single precision)
   Reading file SDS80-NAT80-wTIP3-eq5.tpr, VERSION 2021.2 (single precision)
   Group     0 (         System) has 29315 elements
   Group     1 (          Other) has 29315 elements
   Group     2 (            SDS) has  3360 elements
   Group     3 (            NAT) has    80 elements
   Group     4 (           TIP3) has 25875 elements
   Select a group: Reading frames from gro file 'SDS solution with NAT counterions', 29315 atoms.
   Last frame          0 time    0.000   

   GROMACS reminds you: "Lunatics On Pogo Sticks" (Red Hot Chili Peppers)

   rm: cannot remove 'eq?/#*': No such file or directory
   eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC-gro_GyrRXYZ-PCA.xvg
   eq1/SDS80-NAT80-wTIP3-eq1-CC-PBC-gro_GyrRXYZ-PCA.xvg
   eq2/SDS80-NAT80-wTIP3-eq2-CC-PBC-gro_GyrRXYZ-PCA.xvg
   eq3/SDS80-NAT80-wTIP3-eq3-CC-PBC-gro_GyrRXYZ-PCA.xvg
   eq4/SDS80-NAT80-wTIP3-eq4-CC-PBC-gro_GyrRXYZ-PCA.xvg
   eq5/SDS80-NAT80-wTIP3-eq5-CC-PBC-gro_GyrRXYZ-PCA.xvg

Wait for the opertaion to finish! -- Watch out for the *asterisk* (star symbol) next to the above code block to turn into a *number*.

The files can be directly opened and processed in Grace (xmgrace) plotting software, or using Matplotlib. The radius of gyration evolution through the final configurations from each of the equilibration stages is illustrated below.

.. code-block:: ipython3

   eq0 = np.loadtxt("eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC-gro_GyrRXYZ-PCA.xvg", comments=("@", "#") ,unpack=True)
   eq1 = np.loadtxt("eq1/SDS80-NAT80-wTIP3-eq1-CC-PBC-gro_GyrRXYZ-PCA.xvg", comments=("@", "#") ,unpack=True)
   eq2 = np.loadtxt("eq2/SDS80-NAT80-wTIP3-eq2-CC-PBC-gro_GyrRXYZ-PCA.xvg", comments=("@", "#") ,unpack=True)
   eq3 = np.loadtxt("eq3/SDS80-NAT80-wTIP3-eq3-CC-PBC-gro_GyrRXYZ-PCA.xvg", comments=("@", "#") ,unpack=True)
   eq4 = np.loadtxt("eq4/SDS80-NAT80-wTIP3-eq4-CC-PBC-gro_GyrRXYZ-PCA.xvg", comments=("@", "#") ,unpack=True)
   eq5 = np.loadtxt("eq5/SDS80-NAT80-wTIP3-eq5-CC-PBC-gro_GyrRXYZ-PCA.xvg", comments=("@", "#") ,unpack=True)
   #eq6 = np.loadtxt("eq6/SDS80-NAT80-wTIP3-eq6-CC-PBC-gro_GyrRXYZ-PCA.xvg", comments=("@", "#") ,unpack=True)

   #x = [0, 1, 2, 3, 4, 5, 6]
   x = [0, 1, 2, 3, 4, 5]

   plt.figure(figsize=(8,6))

   for i in range(1, len(eq0)):
   #    y = [eq0[i], eq1[i], eq2[i], eq3[i], eq4[i], eq5[i], eq6[i]]
       y = [eq0[i], eq1[i], eq2[i], eq3[i], eq4[i], eq5[i]]
       plt.plot(x, y, '.-')

   plt.title("Radius of gyration and its components (PCA) \n SDS micelle of 80 molecules at the origin", size=12)
   plt.xlabel("Equilibration Stage")
   plt.show()

.. image:: images/GMX_SDS_Ball_Tutorial_2w_output_02.png
   :alt: No description has been provided for this image

We see that the size of the micelle appears to converge rather quickly within just under one nanosecond of equilibration.

The question remains though: whether the micelle adopts its natural compact structure with very little water content in its interior? - In order to check this we can employ the solvation analysis utility called ``ana-solvent``:

.. code-block:: ipython3

   !ana-solvent --help

.. code-block:: text

   ##################################################
   #                                                #
   #  Shapespyer - soft matter structure generator  #
   #  Solvation analysis for a cluster of solute(s) #
   #                                                #
   #  Author: Andrey Brukhno (c) 2020-23            #
   #          Daresbury Laboratory, SCD, STFC/UKRI  #
   #                                                #
   ##################################################

   Extracting solvent molecules bound to within a sphere or a spherical layer.
   Optionally, also extracting solvation shell subset for specific atomic species.

   ======
   Usage:
   ======

   ana-solvent [-d <dio>] -i <inp> -o <out> -x <ext> -s <solvent> -n <nsatm> -r <rs> [-c <cluster> -a <atoms>]

   --dio=<dio> : in/out directory (optional) {.}
   --box=<box> : input  file with box dimensions: Lx Ly Lz {config.box}
   --inp=<inp> : input  file with system coordinates where solute cluster is centered at origin {config.gro}
   --out=<out> : output file base name, to be automatically extended with appropriate suffices {config}
   --ext=<ext> : output file extension {.gro}

   --solvent=<solvent_name>
               : name of solvent molecules to extract {SOL}
   --nsatm=<n_solvent_atoms>
               : number of atoms per solvent molecule {3}
   --cluster=<solute_names>
               : name(s) of solute(s) forming a cluster (comma-delimited) {N/A}
   --atoms=<atom_names>
               : name(s) of solvated atom(s), one per solute in the cluster (comma-delimited) {N/A}
   --rs=<r_ext[,r_int[,r_shell]>
               : radius/radii of bounding sphere(s) centered at origin {1.0}; if more than one entry given:
               : the first entry must always be the radius of the external bounding sphere,
               : the second entry must be the radius of the internal bounding sphere,
               : the third entry must be the radius of shells centered at atom(s) specified in <atoms>;
               : i.e. it is necessary if at least one entry is given by <cluster> and <atoms> options

In the simplest use case the script finds and extracts all solvent molecules within a sphere of a given radius (nm) at the center of the simulation box. Therefore, before using it one has to rearrange the original configuration so that a cluster of solute molecules is placed accordingly.

For the purpose of illustarting the usage of the script, we can run it on the final configuration of the energy minimisation stage (i.e. in ``eq0``) where the micelle's center of mass deviates very little from the box center (*note that the output is redirected to the log file!*):

.. code-block:: ipython3

   !ana-solvent --dio=eq0 -b SDS80-NAT80-wTIP3-eq0.box -i SDS80-NAT80-wTIP3-eq0.gro -o SDS80-NAT80-wTIP3-eq0 -x .gro -s TIP3 -n 3 -r 1.0 > SDS80-NAT80-wTIP3-eq0_ana_solv.log

.. code-block:: ipython3

   !pwd
   !ls eq0/*nm.gro

.. code-block:: text

   /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball
   eq0/config_TIP3_Rc_3.3nm.gro  eq0/SDS80-NAT80-wTIP3-eq0_TIP3_Rc_1.0nm.gro

As we see, the script created a new configuration file ``SDS80-NAT80-wTIP3-eq0_TIP3_Rc_1.0nm.gro`` containing only the extracted water molecules. Below we visualise its contents overlayed with the view of SDS micelle:

.. code-block:: ipython3

   mols = ['eq0/SDS80-NAT80-wTIP3-eq0_TIP3_Rc_1.0nm.gro', './configS_SDS_ball_mi41_lr16_dm4A.gro']

   view1 = nv.show_structure_file("eq0/SDS80-NAT80-wTIP3-eq0_TIP3_Rc_1.0nm.gro", gui=True)
   view1.add_component("./configS_SDS_ball_mi41_lr16_dm4A.gro")
   view1

.. code-block:: text

   NGLWidget()

.. code-block:: text

   Tab(children=(Box(children=(Box(children=(Box(children=(Label(value='step'), IntSlider(value=1, min=-100)), la…

It is more convenient, however, to use another script, called ``gmx-ana-solvation``, which automates the job by calling the above script in a few useful scenarios.

.. code-block:: ipython3

   !gmx-ana-solvation -h

.. code-block:: text

   ///////////////////////////////////////////////////////////////////////////////////
   //                                                                               //
   //   Workflow for running Gromacs MD jobs for complex multicomponent systems     //
   //   by Dr Andrey Brukhno (c) 2020-2023, Daresbury Laboratory, SCD, STFC, UKRI   //
   //                                                                               //
   ///////////////////////////////////////////////////////////////////////////////////

   - Extracting solvent within a sphere at the origin, with input from .gro file
   - Prior the solvation analysis the input is processed to center the solute cluster 

   ============
    Main usage
   ============

   > gmx-ana-solvation -h
   > gmx-ana-solvation --help
   > gmx-ana-solvation <task_name> [<solvent> <natoms> <range>]
   > gmx-ana-solvation <task_name> [<solvent> <natoms> <range> [<cluster> [<atoms>]]]

   ---------------------
    mandatory parameter
   ---------------------
    task_name  - the base file name excluding file extension(s)

   ---------------------
    optional parameters
   ---------------------
    solvent    - solvent name {SOL}

    natoms     - number of atoms per solvent molecule {3};

    range      - a set of radii specifying the spherical layer(s) 
                 and possibly the width of the solvation shell
                 in the following format: 'Rext[,Rint[,dR/Rshl]]'
                 {defaults: Rext = 1.0, Rint = 0.0}

    cluster    - solute name(s) for species forming a cluster (comma-delimited)

    atoms      - atom name(s), one per solute species (comma-delimited)

   ------
   NOTE1: If only the solvent name is provided, the default solute species 
          to be treated as a cluster will be the first one found, which 
          corresponds to entry #2 in the <task_name>.ndx file.

   NOTE2: If more than one solute name provided, the joint group for the respective 
          solutes must be found in the <task_name>.ndx file and be named as follows: 
          '<solute1>_<solute2>' (i.e. the solute names must be joined by underscore).
          In this case all the specified solute species will be considered to form 
          a cluster which will be centered at the origin.

   NOTE3: If the atom name(s) NOT given, i.e. solvent and solute names are specified, 
          solvent molecules are extracted from within the specified spherical 
          layer [Rint, Rext] with the solute cluster's COM placed at the origin;
          In this case 'range' should include either ONLY ONE value (Rext) 
          or ALL THREE values, where the last one must be either a (whole) number
          of subdivisions (Nsub) to be considered between Rint and Rext,
          or the radius increment (dR < 1 nm) for stepwise iteration.

   NOTE4: With the atom name(s) given, i.e. the 6-th (last) argument is present,
          solvent molecules are exrtacted from within the solvation shells (Rshell)
          around the atoms with the given name(s) found on the corresponding solute(s).
   ------

   ===============
    Prerequisites 
   ===============
    The following files must be found in the current directory:

    <task_name>.mdp / <task_name>_noSOL.mdp (system without solvent)
    <task_name>.top / <task_name>_noSOL.top (system without solvent)
    <task_name>.tpr
    <task_name>.gro
    <task_name>.ndx

   ----------
    Examples
   ----------
   1. Single round of extraction of water molecules bound by sphere of radius 3.0 nm:
      gmx-ana-solvation SDS62-NAT62-wTIP3-eq1 TIP3 3 3.0

   2. Stepwise extraction of water molecules in spheres of radii in [1.0,3.0] with dR=0.5:
      gmx-ana-solvation SDS62-NAT62-wTIP3-eq1 TIP3 3 3,1,0.5

   3. Single round of extraction of water in solvation shells within 0.5 nm by C17 atoms 
      on SDS species within spherical layer between Rint=1.0 and Rext=3.0 nm:
      gmx-ana-solvation SDS62-NAT62-wTIP3-eq1 TIP3 3 3,1,0.5 SDS C17

One can automate this routine even further by running the script in a loop over all the subdirectories ``eq*``:

.. code-block:: ipython3

   !pwd
   !for d in eq?; do echo "going in ${d}"; cd ${d}; gmx-ana-solvation SDS80-NAT80-wTIP3-${d} TIP3 3  3.0,0.25,0.25; cd - ; done > SDS80-NAT80-wTIP3-eqs_ana_solv.log 

.. code-block:: text

   /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball

Wait for the opertaion to finish! -- Watch out for the *asterisk* next to the above code block to turn into a *number*.

This command results in a number of configuration files created in each of the subdirectories, corresponding to the given cavity sizes.

Check it, for example, in ``eq0``:

.. code-block:: ipython3

   #!ls
   !ls eq0/*PBC_TIP3_*gro

.. code-block:: text

   eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC_TIP3_Rc_0.25nm.gro
   eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC_TIP3_Rc_0.5nm.gro
   eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC_TIP3_Rc_0.75nm.gro
   eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC_TIP3_Rc_1.0nm.gro
   eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC_TIP3_Rc_1.25nm.gro
   eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC_TIP3_Rc_1.5nm.gro
   eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC_TIP3_Rc_1.75nm.gro
   eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC_TIP3_Rc_2.0nm.gro
   eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC_TIP3_Rc_2.25nm.gro
   eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC_TIP3_Rc_2.5nm.gro
   eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC_TIP3_Rc_2.75nm.gro
   eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC_TIP3_Rc_3.0nm.gro

Additionally, the data for the number of water molecules and the corresponding number of atoms for each Rc have also been collected in all the ``eq#`` subdirectories:

.. code-block:: ipython3

   !ls eq?/*_TIP3_*dat

.. code-block:: text

   eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC_TIP3_Rc-Natms.dat
   eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC_TIP3_Rc-Nmols.dat
   eq1/SDS80-NAT80-wTIP3-eq1-CC-PBC_TIP3_Rc-Natms.dat
   eq1/SDS80-NAT80-wTIP3-eq1-CC-PBC_TIP3_Rc-Nmols.dat
   eq2/SDS80-NAT80-wTIP3-eq2-CC-PBC_TIP3_Rc-Natms.dat
   eq2/SDS80-NAT80-wTIP3-eq2-CC-PBC_TIP3_Rc-Nmols.dat
   eq3/SDS80-NAT80-wTIP3-eq3-CC-PBC_TIP3_Rc-Natms.dat
   eq3/SDS80-NAT80-wTIP3-eq3-CC-PBC_TIP3_Rc-Nmols.dat
   eq4/SDS80-NAT80-wTIP3-eq4-CC-PBC_TIP3_Rc-Natms.dat
   eq4/SDS80-NAT80-wTIP3-eq4-CC-PBC_TIP3_Rc-Nmols.dat
   eq5/SDS80-NAT80-wTIP3-eq5-CC-PBC_TIP3_Rc-Natms.dat
   eq5/SDS80-NAT80-wTIP3-eq5-CC-PBC_TIP3_Rc-Nmols.dat

.. code-block:: ipython3

   !cat eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC_TIP3_Rc-Nmols.dat

.. code-block:: text

   # Radius of spherical cavity / nm	# Number of solvent molecules 'TIP3' in cavity
   .250	1
   .500	18
   .750	63
   1.000	107
   1.250	111
   1.500	142
   1.750	248
   2.000	453
   2.250	752
   2.500	1160
   2.750	1724
   3.000	2435

The data collected over all the equilibration stages are illustarted in the following graph:

.. code-block:: ipython3

   eq0 = np.loadtxt("eq0/ana0/SDS80-NAT80-wTIP3-eq0-CC-PBC_TIP3_Rc-Nmols.dat", comments=("@", "#") ,unpack=True)
   eq1 = np.loadtxt("eq1/ana0/SDS80-NAT80-wTIP3-eq1-CC-PBC_TIP3_Rc-Nmols.dat", comments=("@", "#") ,unpack=True)
   eq2 = np.loadtxt("eq2/ana0/SDS80-NAT80-wTIP3-eq2-CC-PBC_TIP3_Rc-Nmols.dat", comments=("@", "#") ,unpack=True)
   eq3 = np.loadtxt("eq3/ana0/SDS80-NAT80-wTIP3-eq3-CC-PBC_TIP3_Rc-Nmols.dat", comments=("@", "#") ,unpack=True)
   eq4 = np.loadtxt("eq4/ana0/SDS80-NAT80-wTIP3-eq4-CC-PBC_TIP3_Rc-Nmols.dat", comments=("@", "#") ,unpack=True)
   eq5 = np.loadtxt("eq5/ana0/SDS80-NAT80-wTIP3-eq5-CC-PBC_TIP3_Rc-Nmols.dat", comments=("@", "#") ,unpack=True)
   #eq6 = np.loadtxt("eq6/ana0/SDS80-NAT80-wTIP3-eq6-CC-PBC_TIP3_Rc-Nmols.dat", comments=("@", "#") ,unpack=True)

   #x = [eq0[0], eq1[0], eq2[0], eq3[0], eq4[0], eq5[0], eq6[0]]
   #y = [eq0[1], eq1[1], eq2[1], eq3[1], eq4[1], eq5[1], eq6[1]]
   #l = ['eq0', 'eq1', 'eq2', 'eq3', 'eq4', 'eq5', 'eq6']
   x = [eq0[0], eq1[0], eq2[0], eq3[0], eq4[0], eq5[0]]
   y = [eq0[1], eq1[1], eq2[1], eq3[1], eq4[1], eq5[1]]
   l = ['eq0', 'eq1', 'eq2', 'eq3', 'eq4', 'eq5']

   plt.figure(figsize=(8,6))

   for i in range(len(x)):
       plt.plot(x[i], y[i], '.-', label=l[i])

   plt.title("Water content in spherical activity \n SDS micelle of 80 molecules at the origin", size=12)
   plt.xlabel("R / nm")
   plt.ylabel("N(water)")
   plt.legend(loc="upper left")
   plt.show()

.. image:: images/GMX_SDS_Ball_Tutorial_2w_output_03.png
   :alt: No description has been provided for this image

We can also verify visually in NGL View or VMD that all the water molecules that are initially present within the micelle interior at stages ``eq0`` and ``eq1`` are displaced towards its exterior in the final configurations from the later stages.

**eq0:** Water content within 2 nm of the SDS micelle:

.. code-block:: ipython3

   water = 'eq0/SDS80-NAT80-wTIP3-eq0-CC-PBC_TIP3_Rc_2.0nm.gro'
   micelle = './configS_SDS_ball_mi41_lr16_dm4A.gro'

   view2 = nv.show_structure_file(water)
   #view2.add_component(nv.FileStructure(micelle))

   view2

.. code-block:: text

   NGLWidget()

**eq5:**

.. code-block:: ipython3

   water1 = 'eq5/SDS80-NAT80-wTIP3-eq5-CC-PBC_TIP3_Rc_2.0nm.gro'

   view3 = nv.show_structure_file(water1, gui=True)
   #view3.add_component(nv.FileStructure(water))

   view3

.. code-block:: text

   NGLWidget()

.. code-block:: text

   Tab(children=(Box(children=(Box(children=(Box(children=(Label(value='step'), IntSlider(value=1, min=-100)), la…

Linking to the SANS analyses
----------------------------

The analysis we can do to link to SANS, is to calculate the **mass densities** and **scattering length densities (SLD)** for the final configurations obtained at different equilibration stages (say, ``eq0``, ``eq2`` and ``eq5`` -- simply replace ``eq0`` accordingly):

.. code-block:: ipython3

   #!pwd
   #%cd ref-equil-ball
   %cd eq0
   !ana-solution --box SDS80-NAT80-wTIP3-eq0.box --inp SDS80-NAT80-wTIP3-eq0-CC-PBC.gro --ext .gro -s TIP3 -n 3 -r 3.3,0.0,0.1 -c SDS --dens=[ALL] > ana-solution_eq0_Rc_3.3nm.log
   !ls *nsld* *mden*
   %cd ..

.. code-block:: text

   /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball/eq0
   SDS80-NAT80-wTIP3-eq0-CC-PBC_mden_ATM.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_mden_ATM-H2O.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_mden_C.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_mden_CH2.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_mden_CH3.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_mden_D2O.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_mden_GRP.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_mden_GRP-H2O.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_mden_H2O.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_mden_H.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_mden_O.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_mden_S.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_mden_SO4.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_ATM-D2O.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_ATM.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_ATM-H2O.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_C.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_CH2.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_CH3.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_D2O.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_GRP-D2O.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_GRP.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_GRP-H2O.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_H2O.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_H.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_O.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_S.dat
   SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_SO4.dat
   /home/user/shapespyer/examples/GMX_SDS_Ball/ref-equil-ball

.. code-block:: ipython3

   SO4 = np.loadtxt("eq0/ana0/SDS80-NAT80-wTIP3-eq0-CC-PBC_mden_SO4.dat", comments=("@", "#") ,unpack=True)
   CH2 = np.loadtxt("eq0/ana0/SDS80-NAT80-wTIP3-eq0-CC-PBC_mden_CH2.dat", comments=("@", "#") ,unpack=True)
   CH3 = np.loadtxt("eq0/ana0/SDS80-NAT80-wTIP3-eq0-CC-PBC_mden_CH3.dat", comments=("@", "#") ,unpack=True)
   H2O = np.loadtxt("eq0/ana0/SDS80-NAT80-wTIP3-eq0-CC-PBC_mden_H2O.dat", comments=("@", "#") ,unpack=True)
   ALL = np.loadtxt("eq0/ana0/SDS80-NAT80-wTIP3-eq0-CC-PBC_mden_GRP-H2O.dat", comments=("@", "#") ,unpack=True)

   x = [SO4[0], CH2[0], CH3[0], H2O[0], ALL[0]]
   y = [SO4[1], CH2[1], CH3[1], H2O[1], ALL[1]]
   l = ['SO4', 'CH2', 'CH3', 'H2O', 'ALL']

   plt.figure(figsize=(8,6))

   for i in range(len(x)):
       plt.plot(x[i], y[i], '.-', label=l[i])

   plt.title("Mass densitites for SDS micelle of 80 molecules - stage eq0", size=12)
   plt.xlabel("R / nm")
   plt.ylabel("density (g cm$^-3$)")
   plt.legend(loc="upper center")
   plt.show()

.. image:: images/GMX_SDS_Ball_Tutorial_2w_output_04.png
   :alt: No description has been provided for this image

.. code-block:: ipython3

   SO4 = np.loadtxt("eq0/ana0/SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_SO4.dat", comments=("@", "#") ,unpack=True)
   CH2 = np.loadtxt("eq0/ana0/SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_CH2.dat", comments=("@", "#") ,unpack=True)
   CH3 = np.loadtxt("eq0/ana0/SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_CH3.dat", comments=("@", "#") ,unpack=True)
   H2O = np.loadtxt("eq0/ana0/SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_H2O.dat", comments=("@", "#") ,unpack=True)
   ALL = np.loadtxt("eq0/ana0/SDS80-NAT80-wTIP3-eq0-CC-PBC_nsld_GRP-H2O.dat", comments=("@", "#") ,unpack=True)

   x = [SO4[0], CH2[0], CH3[0], H2O[0], ALL[0]]
   y = [SO4[1], CH2[1], CH3[1], H2O[1], ALL[1]]
   l = ['SO4', 'CH2', 'CH3', 'H2O', 'ALL']

   plt.figure(figsize=(8,6))

   for i in range(len(x)):
       plt.plot(x[i], y[i], '.-', label=l[i])

   plt.title("SLD's for SDS micelle of 80 molecules - stage eq0", size=12)
   plt.xlabel("R / nm")
   plt.ylabel("SLD $10^-6$ / $A^2$")
   plt.legend(loc="upper left")
   plt.show()

.. image:: images/GMX_SDS_Ball_Tutorial_2w_output_05.png
   :alt: No description has been provided for this image

**NOTE:** We can use the insights about density and SLD distributions gained from simulation to inform our SANS modelling in SasView!

**eq0:** As we can see from the above plots, there is a clear structure in the chemical group distributions within the initial SDS configuration (perfectly spherical micelle). This is also reflected in the total SLD profile (violet), albeit in the middle region (R = 1.1 ... 2.4 nm) the interplay between CH2 groups and water is such that the SLD level (just above -0.5) is virtually the same as that for pure water (-0.56).

At the same time the SO4 and CH3 groups stand out due to their distinct SLD's and being located exactly on the outer and inner surfaces, correspondingly.

.. code-block:: ipython3

   SO4 = np.loadtxt("eq2/ana0/SDS80-NAT80-wTIP3-eq2-CC-PBC_mden_SO4.dat", comments=("@", "#") ,unpack=True)
   CH2 = np.loadtxt("eq2/ana0/SDS80-NAT80-wTIP3-eq2-CC-PBC_mden_CH2.dat", comments=("@", "#") ,unpack=True)
   CH3 = np.loadtxt("eq2/ana0/SDS80-NAT80-wTIP3-eq2-CC-PBC_mden_CH3.dat", comments=("@", "#") ,unpack=True)
   H2O = np.loadtxt("eq2/ana0/SDS80-NAT80-wTIP3-eq2-CC-PBC_mden_H2O.dat", comments=("@", "#") ,unpack=True)
   ALL = np.loadtxt("eq2/ana0/SDS80-NAT80-wTIP3-eq2-CC-PBC_mden_GRP-H2O.dat", comments=("@", "#") ,unpack=True)

   x = [SO4[0], CH2[0], CH3[0], H2O[0], ALL[0]]
   y = [SO4[1], CH2[1], CH3[1], H2O[1], ALL[1]]
   l = ['SO4', 'CH2', 'CH3', 'H2O', 'ALL']

   plt.figure(figsize=(8,6))

   for i in range(len(x)):
       plt.plot(x[i], y[i], '.-', label=l[i])

   plt.title("Mass densitites for SDS micelle of 80 molecules - stage eq2", size=12)
   plt.xlabel("R / nm")
   plt.ylabel("density (g cm$^-3$)")
   plt.legend(loc="upper center")
   plt.show()

.. image:: images/GMX_SDS_Ball_Tutorial_2w_output_06.png
   :alt: No description has been provided for this image

.. code-block:: ipython3

   SO4 = np.loadtxt("eq2/ana0/SDS80-NAT80-wTIP3-eq2-CC-PBC_nsld_SO4.dat", comments=("@", "#") ,unpack=True)
   CH2 = np.loadtxt("eq2/ana0/SDS80-NAT80-wTIP3-eq2-CC-PBC_nsld_CH2.dat", comments=("@", "#") ,unpack=True)
   CH3 = np.loadtxt("eq2/ana0/SDS80-NAT80-wTIP3-eq2-CC-PBC_nsld_CH3.dat", comments=("@", "#") ,unpack=True)
   H2O = np.loadtxt("eq2/ana0/SDS80-NAT80-wTIP3-eq2-CC-PBC_nsld_H2O.dat", comments=("@", "#") ,unpack=True)
   ALL = np.loadtxt("eq2/ana0/SDS80-NAT80-wTIP3-eq2-CC-PBC_nsld_GRP-H2O.dat", comments=("@", "#") ,unpack=True)

   x = [SO4[0], CH2[0], CH3[0], H2O[0], ALL[0]]
   y = [SO4[1], CH2[1], CH3[1], H2O[1], ALL[1]]
   l = ['SO4', 'CH2', 'CH3', 'H2O', 'ALL']

   plt.figure(figsize=(8,6))

   for i in range(len(x)):
       plt.plot(x[i], y[i], '.-', label=l[i])

   plt.title("SLD's for SDS micelle of 80 molecules - stage eq2", size=12)
   plt.xlabel("R / nm")
   plt.ylabel("SLD $10^-6$ / $A^2$")
   plt.legend(loc="upper left")
   plt.show()

.. image:: images/GMX_SDS_Ball_Tutorial_2w_output_07.png
   :alt: No description has been provided for this image

**eq2:** Upon quick equilibration with **flat-bottom restraints** applied to the tails (inwards, R < 2 nm), the chemical groups mixed up a bit, but there is still clear structure prevailing in the micelle -- see the SO4 and CH3 contributions, but also water distribution with a distinct 'well' in the middle R-range (R = 0.9 ... 2.0 nm).

Yet, this might present a challenge for SANS modelling due to the total SLD level varying only moderately around the SLD of pure water (-0.56).

**NOTE:** By using the GenSasCalc tool in SasView, one can calculate the average intensity **I(q) profile** for a specific configuration loaded from a PDB file, and then try and fit the obtained profile with one the available theoretical models (a 'theory' in terms of SasView). In the case of a roughly spherically symmetric micelle the best approach is to start with one of the models under the **Sphere** category.

.. code-block:: ipython3

   SO4 = np.loadtxt("eq5/ana0/SDS80-NAT80-wTIP3-eq5-CC-PBC_mden_SO4.dat", comments=("@", "#") ,unpack=True)
   CH2 = np.loadtxt("eq5/ana0/SDS80-NAT80-wTIP3-eq5-CC-PBC_mden_CH2.dat", comments=("@", "#") ,unpack=True)
   CH3 = np.loadtxt("eq5/ana0/SDS80-NAT80-wTIP3-eq5-CC-PBC_mden_CH3.dat", comments=("@", "#") ,unpack=True)
   H2O = np.loadtxt("eq5/ana0/SDS80-NAT80-wTIP3-eq5-CC-PBC_mden_H2O.dat", comments=("@", "#") ,unpack=True)
   ALL = np.loadtxt("eq5/ana0/SDS80-NAT80-wTIP3-eq5-CC-PBC_mden_GRP-H2O.dat", comments=("@", "#") ,unpack=True)

   x = [SO4[0], CH2[0], CH3[0], H2O[0], ALL[0]]
   y = [SO4[1], CH2[1], CH3[1], H2O[1], ALL[1]]
   l = ['SO4', 'CH2', 'CH3', 'H2O', 'ALL']

   plt.figure(figsize=(8,6))

   for i in range(len(x)):
       plt.plot(x[i], y[i], '.-', label=l[i])

   plt.title("Mass densitites for SDS micelle of 80 molecules - stage eq5", size=12)
   plt.xlabel("R / nm")
   plt.ylabel("density (g cm$^-3$)")
   plt.legend(loc="upper center")
   plt.show()

.. image:: images/GMX_SDS_Ball_Tutorial_2w_output_08.png
   :alt: No description has been provided for this image

.. code-block:: ipython3

   SO4 = np.loadtxt("eq5/ana0/SDS80-NAT80-wTIP3-eq5-CC-PBC_nsld_SO4.dat", comments=("@", "#") ,unpack=True)
   CH2 = np.loadtxt("eq5/ana0/SDS80-NAT80-wTIP3-eq5-CC-PBC_nsld_CH2.dat", comments=("@", "#") ,unpack=True)
   CH3 = np.loadtxt("eq5/ana0/SDS80-NAT80-wTIP3-eq5-CC-PBC_nsld_CH3.dat", comments=("@", "#") ,unpack=True)
   H2O = np.loadtxt("eq5/ana0/SDS80-NAT80-wTIP3-eq5-CC-PBC_nsld_H2O.dat", comments=("@", "#") ,unpack=True)
   ALL = np.loadtxt("eq5/ana0/SDS80-NAT80-wTIP3-eq5-CC-PBC_nsld_GRP-H2O.dat", comments=("@", "#") ,unpack=True)

   x = [SO4[0], CH2[0], CH3[0], H2O[0], ALL[0]]
   y = [SO4[1], CH2[1], CH3[1], H2O[1], ALL[1]]
   l = ['SO4', 'CH2', 'CH3', 'H2O', 'ALL']

   plt.figure(figsize=(8,6))

   for i in range(len(x)):
       plt.plot(x[i], y[i], '.-', label=l[i])

   plt.title("SLD's for SDS micelle of 80 molecules - stage eq5", size=12)
   plt.xlabel("R / nm")
   plt.ylabel("SLD 10^-6 A^-2)")
   plt.legend(loc="upper left")
   plt.show()

.. image:: images/GMX_SDS_Ball_Tutorial_2w_output_09.png
   :alt: No description has been provided for this image
