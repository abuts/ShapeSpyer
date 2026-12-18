GMX workflow for Mixed Lipids vesicle
=====================================

**NOTE:** Before attempting to follow this tutorial, please make sure that the necessary packages are installed in their environment: ``numpy``, ``matplotlib``, ``nglview``, ``ipywidgets``. The Shapespyer installation instructions can be found here: `https://simnavi.gitlab.io/shapespyer.io/installation.html <https://simnavi.gitlab.io/shapespyer.io/installation.html>`__

This tutorial illustrates how to create, equilibrate a vesicle composed of a mixture of lipids: DOPC, DPPC and Cholesterol.

All three compounds are commonly found as components of mammalian cell membranes. DOPC and DPPC are zwitterionic phospholipids. They differ by the length of their hydrocarbon tails: DOPC having additional pair of CH2 groups on each of its tails in comparison to DPPC. While hydrocarbon tails on DPPC are fully saturated, possessing only *single* CH2-CH2 bonds triplets of which are largely arranged in *trans*-confgirations, DOPC has a double bond between two unsaturated C-atoms (CH1=CH1) in the middle of each tail.

.. image:: images/DOPC_DPPC_CHL_h250.png
   :alt: DOPC kinks

The differences in chemical structure of the two molecules result in distinct properties of DOPC and DPPC bilayers, such as bilayer thickness, area per lipid and molecular order within bilayer leaflets. In particular, due to prevailing *trans*-configurations in CH2\\CH2\\CH2 triplets, DPPC tails tend to attain mostly straight and aligned conformations (below 41 C), which allows for efficient packing and ordering of DPPC lipids in each leaflet, resulting in so-called 2D *gel* phase (liquid crystalline like). In contrast, DOPC tails exibit *cis*-kinks around double bonds (CH2\\CH1=CH1/CH2), which prevents ordering of the DOPC lipids and results in a fluid phase with larger area per lipid, *cf.* ~72 Å² (DOPC fluid) vs ~50 Å² (DPPC gel) at 30°C, and reduced thickness, *cf.* ~36 Å (DOPC fluid) vs ~40 Å (DPPC gel).

Cholesterol is a vital 'waxy' lipid compound essential for animal life, acting as a key building block of cell membranes, effecting fluidity regulation and cell structure.

In this tutorial, we will use Shapespyer to generate a DOPC-DPPC-CHL vesicle using Shapespyer, prepare (and run) a Gromacs simulation for it and do post-simulation analysis.

1. Create a well packed vesicle

2. Solvate the structure in water

3. Relax the structure by energy minisation and equilibrate it in a few stages

4. Perform post-simulation analysis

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

   #save the box_layout for all visualisations
   box_layout = Layout(display='flex',
                       flex_flow='column',
                       width='100%')

.. code-block:: ipython3

   # list the contents of the 'inp' dir
   # !ls
   !ls inp

.. code-block:: text

   DOPC-DPPC-CHL.gro  solutes-posres.txt

A sample configuration file containing 3D coordinates of all three compunds is provided (in GRO format). Note that we use configurations of DOPC and DPPC with **aligned tails**, which are better suited for packing in the initial vesicle structure.

This file can be used as input for script ``shape``.

**NOTE:** User is advised to check both initial (input) and final (output) molecular structures (.gro, .xyz, .pdb) visually with the aid of graphical visualisation tools such as NGL Viewer (`https://github.com/nglviewer/nglview <https://github.com/nglviewer/nglview>`__), or VMD (`https://www.ks.uiuc.edu/Research/vmd/ <https://www.ks.uiuc.edu/Research/vmd/>`__).

Here we use NGL Viewer to visualise DOPC-DPPC-CHL.gro

.. code-block:: ipython3

   view = nv.show_structure_file('inp/DOPC-DPPC-CHL.gro')
   view

.. code-block:: text

   NGLWidget()

1. Generating a vesicle
=======================

Let's look at the relevant options in shape by running its help feature:

.. code-block:: ipython3

   !shape -h

.. code-block:: text

   ============
    Notation :
   ------------
   [option]    - an optional command-line parameter (excluding [] brackets if any)
   <VALUE>     - a value to be provided by the user (excluding <> brackets if any)
   {VAL1/VAL2} - a set of alternatives, i.e. mutually exclusive values
   {VALUE(*)}  - an alternative value that can optionally be extended
   VAL1?/VAL2? - values that are planned to be added (i.e. not supported yet)
   {VALUE*}    - the default value in the absence of an option in the user input
   {*}         - no default value assumed
   ============

   usage: shape -i <INP> -o <OUT> -s <SHAPE> [options]

   options:
     -h, --help            show this help message and exit
     -y YAML, --yaml YAML  use a .yaml file to configure options
     -v, --verbose         switch to verbose output with additional info
     -d IODIR, --dio IODIR
                           directory or list of (two) directories for
                           input/output files {'.'*}; example: 'input,output'
     -b IBOX, --box IBOX   input file specifying box dimensions (3 values) or
                           cell matrix (9 values) {shape.box*/<name>.box}
     -i IFILE, --inp IFILE
                           input configuration file containing molecule(s)
                           coordinates {config_inp.gro*/<name>.gro/<name>.xyz/CON
                           FIG(*)/FIELD(*)}
     -o ONAME, --out ONAME
                           base name of the output configuration file without
                           extension {config_out*}
     -x OEXT, --xout OEXT  output configuration file extension
                           {.gro*/.xyz/.pdb/.dlp/.dlm}; .dlp/.dlm not used in
                           filename
     --shape SHAPE         DEPRECATED. Use --stype instead. geometrical shape to
                           create
                           {ring*/rod/ball/ves/lat/lat2/lat3/bilayer/monolayer}
     -s STYPE, --stype STYPE
                           geometrical shape to create
                           {ring*/rod/ball/ves/lat/lat2/lat3/bilayer/monolayer}
     -f FILL, --fill FILL  type of molecules' placement for filling in the 'ball'
                           or 'ves' structures {rings*/fibo/mesh}
     -l LRING, --lring LRING
                           number of molecules in the largest ring within the
                           output structure (>9) {0*}
     -t TURNS, --turns TURNS
                           number of full turns in a 'rod', i.e. stack of rings
                           {0*}
     -n NMOLS, --nmols NMOLS
                           number of molecules in the (inner) ball for 'ball' or
                           'ves' structures, for 'fibo' filling only (>9) {0*}
     --layers LAYERS       number of (mono-)layers in the output 'ves' structure
                           and scaling factors for dmin and layer radii {1*}
     --nside NSIDE         number of molecules on the side of a bilayer
     --zsep ZSEP           xy distance between molecules in a bilayer
     -m MOLIDS, --molids MOLIDS
                           list of molecule (residue) indices to pick up from
                           input {1*}; example: '1,3'
     --rnames RNAMES       DEPRECATED. Use '--resnames' instead. List of residue
                           (molecule) names to pick up from input {ANY*};
                           example: 'SDS,CTAB'
     -r RESNAMES, --resnames RESNAMES
                           list of residue (molecule) names to pick up from input
                           {ANY*}; example: 'SDS,CTAB'
     -c CAVR, --cavr CAVR  DEPRECATED. Use '--rmin' instead. minimum radius of
                           internal cavity in the center of the generated
                           structure {0.25* nm}
     --rmin RMIN           minimum radius of internal cavity in the center of the
                           generated structure {0.25* nm}
     --dmin DMIN           minimum distance between 'bone' atoms in the generated
                           structure {0.5 * nm}
     --ldpd LDPD           DPD length scale of input/output configuration files
                           in nm {0.1 nm}; only needed for DL_MESO
     --origin ORIGIN       either COG, COM or COB (center of bounding box) is
                           placed at the origin {'cog'*,'com','cob'}
     --offset OFFSET       offset (shift) for the structure's origin {[0,0,0]*}
     --alpha ALPHA         initial azimuth angle (in XY plane), for molecules on
                           the 'equator' ring (0,...,360) {0.0* degrees}
     --theta THETA         initial altitude angle (w.r.t. OZ axis), for molecules
                           on the 'equator' ring (0,...,180) {0.0* degrees}
     --sbuff SBUFF         solvation buffer size around the generated structure
                           {1.0* nm}
     --fxz                 use 'XZ-flattened' initial molecule orientation to
                           minimise its 'spread' along Y axis
     --rev                 reverse 'internal' <-> 'external' atom indexing in
                           each of the picked-up molecules
     --frc FRC             DEPRECATED. Use '--fracs' instead. Average fractions
                           of the compounds in the structure; example: [0.4,0.6]
     --fracs FRACS         average fractions of the compounds in the structure;
                           example: [0.4,0.6]
     --mint MINT           'interior' atom indices (one per input species),
                           closer to the structure center {1*}; example: '41,40'
     --mext MEXT           'exterior' atom indices (one per input species),
                           farther from the structure center {2*}; example:
                           '0,16'
     --nl NL               3D lattice number or a list of 3 numbers, i.e. number
                           of nodes in each dimension on a cubic 3D lattice {1*}
     --nx NX               DEPRECATED. Use --nl instead. lattice number in X,
                           i.e. number of nodes in X dimension on a rectangular
                           3D lattice {1*}
     --ny NY               DEPRECATED. Use --nl instead. lattice number in Y,
                           i.e. number of nodes in Y dimension on a rectangular
                           3D lattice {1*}
     --nz NZ               DEPRECATED. Use --nl instead. lattice number in Z,
                           i.e. number of nodes in Z dimension on a rectangular
                           3D lattice {1*}

   End of help (nothing done)

----

We will use the following options:

- **-d** (**--dio**) : specifies one or two (sub)directories (delimited by a comma without spaces) where to (i) find input file(s) and (o) store output file(s);

  **Note:** If a single path is specified, then it will be used for both input and output;

  In our case ``--dio=inp,.``, i.e. input will be searched for in ``inp`` and output will be stored in the current directory (``.``);

- **-i** (**--inp**) : takes the name of (or path to) the input file containing the template coordinates of distinct molecular species to be used;

  **Note:** ``-i`` can specify the *relative* path to the input file, in which case it will be appended the (first) path provided with ``--dio`` option if any.

- **-o** (**--out**) : sets the base-name for the output and log files, where the main (configuration) output will contain the coordinates of all the generated molecules placed in the requested configuration;

  **Note:** If the output file extension is not appended directly to the base-name, the full output file name will be constructed automatically by adding appropriate suffixes to the base-name to reflect *non-default* parameters provided by the user (complemented by the corresponding numbers where necessary), thereby making output file names very specific for a particular set of options used.

- **-x** (**--xout**) : the output file extension, only used when ``--out`` did not include the extension;

- **-s** (**--stype**) : the shape type to generate, which will be ``ves`` in this case;

- **-r** (**--rnames**) : the residue name(s) to be found and matched in the input configuration file;

- **--mint** : a list of **interior** atom indices, one per molecular component;

- **--mext** : a list of **exterior** atom indices, one per molecular component;

  **Note 1:** ``mint`` and ``mext`` atoms define a **bone vector (director)** in each molecule, allowing for orienting the molecule as desired. Most often ``mext`` atom(s) should be chosen on (or close to) molecule's hydrophilic head-group that is supposed to be exposed to the surrounding aqueous solution, whereas ``mint`` atom(s) are supposed to be picked on (one of) the hydrophobic tail(s).

  **Note 2:** Only ``mint`` atoms on molecules with the **longest bone director** are placed onto the same *internal* surface (= hidden from the solution). The distance between two consecutive layers (leaflets) is defined by ``dmin`` - the minimum separation between either ``mint`` or ``mext`` atoms on the *adjacent internal and external* surfaces, correspondingly.

  **Note 3:** In a ``ball`` (spherical micelle) structure ``mint`` atoms on the longest bone(s) are placed onto the *internal* surface of radius ``rmin``, whereas all ``mext`` atoms are placed onto the same *external* surface of radius ``rmin + max(len(bone))``, and all the bone directors are oriented radially outwards.

  **Note 4:** In a ``ves`` (spherical vesicle) structure ``mext`` atoms on different molecules are placed onto the same *innermost* surface of radius ``rmin`` (i.e. the bone directors' orientation is reversed!), and in all subsequent layers the definition of *external* surface (= exposed to the solution) is alternated between 'outer' and 'inner' with respect to the origin, whereas ``mext`` atoms are still placed on the same external surface in each layer.

- **--rmin** : the minimum (internal cavity) radius of the first (innermost) leaflet;

- **--dmin** : the minimum distance between the COMs of nearest neighbour molecules in the generated structure;

- **--layers** : either a single whole number or a list of one integer and two floats, where the integer sets the number of monolayers (leaflets) in the vesicle (cannot be less than 2), and the floats specify scaling factors for ``dmin`` and ``rmin`` values respectively to be used when switching between consecutive layers in the vesicle; the scaling factors allow for varying the ratio of molecule numbers (and thereby densities) between the two consecutive layers; it requires some trial and error before achieving a particular number ratio.

- **--fracs** : for a **multicomponent** system specifies a list of fractions (or %) of each molecular component; for a **multilayer multicomponent** system with different compositions in each layer, this becomes a list of lists.

The possible allowed combinations of ``--dmin``, ``--rmin``, ``--layers`` and ``--fracs`` options are illustrated in the following diagram.

.. image:: images/Layers_options_flowchart1.png
   :alt: Options

----

A crucial decision to make is to select appropriate ``mint`` and ``mext`` indices on each compound. By default Shapespyer assigns ``mext=0`` (the first atom) and ``mint`` to the last atom index on a molecule, which is reasonale because normally CHARMM topologies for lipids start with the head group and finish at one of the tails. We can briefly check the output of ``shape`` in this case by generating a single ring arrangement.

.. code-block:: ipython3

   !shape -i inp/DOPC-DPPC-CHL.gro -o config -x .gro -r [DOPC,DPPC,CHL] -s ring --rmin 3.0 > shape.log
   !ls -rt conf*

.. code-block:: text

   config_DOPC-DPPC-CHL_ring_lr38_cr30A.gro.inp.yaml
   config_DOPC-DPPC-CHL_ring_lr38_cr30A.gro.yaml
   config_DOPC-DPPC-CHL_ring_lr38_cr30A.gro.log
   config_DOPC-DPPC-CHL_ring_lr38_cr30A.gro

.. code-block:: ipython3

   # Let's check the generated structure
   view = nv.show_structure_file('config_DOPC-DPPC-CHL_ring_lr38_cr30A.gro', gui=True)
   #view.gui_style = "NGL"
   #view.control.spin([0, 0.7071, 0.7071], np.pi)
   view

.. code-block:: text

   NGLWidget()

We see that the placement of the molecules follows the 'rules' described above (see the **Notes #** on ``mint`` and ``mext``). However, even though DOPC and DPPC molecules are placed resonably well with respect to each other, Cholesterol, with its ``mext`` atom (C in the first CH) being placed on the same surface as the N-atoms in DOPC and DPPC, is sticking out way too much from the inner hydrophobic region. The DOPC and DPPC tails could also be better aligned radially if the choice of their ``mint`` picked the C-atoms in their terminal CH3-groups on the shorter tails which are on the same line with the head-group.

One can check that the best choice is in this case: ``mext=[19,19,2]`` and ``mint=[88,84,70]`` in the order of sequence ``--resnames=[DOPC,DPPC,CHL]``, so that the first O atom in Cholesterol (in the polar OH group) would be placed on the same *external* surface with P atoms on DOPC and DPPC.

.. code-block:: ipython3

   # uncomment for a fresh restart
   !mkdir usr-out/
   !mv config* usr-out
   !shape -i inp/DOPC-DPPC-CHL.gro -o config -x .gro -r [DOPC,DPPC,CHL] --mext=[19,19,2] --mint=[88,84,70] -s ring --rmin 3.0 > shape.log
   !ls -rt conf*

.. code-block:: text

   config_DOPC-DPPC-CHL_mi88-84-70_mx19-19-2_ring_lr38_cr30A.gro.inp.yaml
   config_DOPC-DPPC-CHL_mi88-84-70_mx19-19-2_ring_lr38_cr30A.gro.yaml
   config_DOPC-DPPC-CHL_mi88-84-70_mx19-19-2_ring_lr38_cr30A.gro.log
   config_DOPC-DPPC-CHL_mi88-84-70_mx19-19-2_ring_lr38_cr30A.gro

.. code-block:: ipython3

   # Let's check the generated structure
   view = nv.show_structure_file('config_DOPC-DPPC-CHL_mi88-84-70_mx19-19-2_ring_lr38_cr30A.gro', gui=True)
   #view.gui_style = "NGL"
   #view.control.spin([0, 0.7071, 0.7071], np.pi)
   view

.. code-block:: text

   NGLWidget()

One can further improve the initial orientation of molecules by adding ``--fxz`` flag. Try it on your own in the above command!

Summarizing the above, we use the following command to generate a vesicle:

.. code-block:: ipython3

   !mv config* usr-out/
   !shape -i inp/DOPC-DPPC-CHL.gro -o config -x .gro -r [DOPC,DPPC,CHL] --mint [19,19,2] --mext [88,84,70] -s ves --rmin 4.0 --dmin 0.65  --fxz --layers=[2,1.22,0.97] --sbuf 2.0 --fracs [1,1,1] > shape.log
   !ls -rt conf*

.. code-block:: text

   config_DOPC-DPPC-CHL_mi19-19-2_mx88-84-70_frc33x33x33_ves_nmr1483_ml2x1.22x0.97_cr40A_dm6.5A_fxz_sb20A.gro.inp.yaml
   config_DOPC-DPPC-CHL_mi19-19-2_mx88-84-70_frc33x33x33_ves_nmr1483_ml2x1.22x0.97_cr40A_dm6.5A_fxz_sb20A.gro.yaml
   config_DOPC-DPPC-CHL_mi19-19-2_mx88-84-70_frc33x33x33_ves_nmr1483_ml2x1.22x0.97_cr40A_dm6.5A_fxz_sb20A.gro.log
   config_DOPC-DPPC-CHL_mi19-19-2_mx88-84-70_frc33x33x33_ves_nmr1483_ml2x1.22x0.97_cr40A_dm6.5A_fxz_sb20A.gro

**NOTE:** The command given above will output information about the progress made by the script into a log file with the same base name as the main output (i.e. **.gro** configuration file) appended by extension **.log**.

The output configuration contains a vesicle of the internal radius ``rmin=4.0`` (nm) with the same fractions (33.3%) of DOPC, DPPC and Cholesterol molecules placed at minimum distance of 0.65 (nm) between their bone atoms on the *inner* leaflet surfaces.

**NOTE:** We have swapped the indices between ``--mint`` and ``--mext`` options in order to reverse the (default) radial orientation of molecules' bone directors in the vesicle arrangement. One could also use ``--rev`` option to the same effect, without swapping the indices.

Let us visualise the generated vesicle structure in NGL Viewer (or in **VMD launched from a terminal**):

.. code-block:: ipython3

   # This cell produces empty view due to too many atoms in the structure (memory limitation!)

   #view = nv.show_structure_file('config_DOPC-DPPC-CHL_mi19-19-2_mx88-84-70_frc33x33x33_ves_nmr1483_ml2x1.22x0.97_cr40A_dm6.5A_fxz_sb20A.gro', gui=True)
   ##view.gui_style = "NGL"
   #view.control.spin([0, 0.7071, 0.7071], np.pi)
   #view

**NOTE:** With the parameter ``gui=True`` in the ``view`` API as the second argument for ``nv.show_structure_file()`` call, the default (demo) **IPyWidgets GUI** should pop up, providing the user with handy controls to manipulate the visualisation properties. If this does not work on your system, uncomment the next line by removing the hash symbol ``#``, in which case the native **NGL GUI** will be loaded.

1. Solvating the vesicle in water
=================================

To prepare the system for simulation, the initial structure must be solvated first, i.e. water has to be added to surround it by filling in all the empty space in the simulation box (for the box dimentions check the last line in the output gro file).

Let's look at the relevant options in ``gmx-equil-setup.py``:

.. code-block:: ipython3

   !gmx-setup-multi -h

.. code-block:: text

   ///////////////////////////////////////////////////////////////////////////////////
   //                                                                               //
   //   Workflow for running Gromacs MD jobs for complex multi-component systems    //
   //   by Dr Andrey Brukhno (c) 2020-2025, Daresbury Laboratory, SCD, STFC, UKRI   //
   //                                                                               //
   ///////////////////////////////////////////////////////////////////////////////////

   - The script generates Gromacs inputs based on initial configuration file -

   =============
    Main usage: 
   =============

   > gmx-setup-multi.bsh -h
   > gmx-setup-multi.bsh --help
   > gmx-setup-multi.bsh <config_name> <solute_names> <solute_atom_nums> [c-ion_names] [salt_pairs_num [salt_ion1 salt_ion2]]

   -----------------------
    mandatory parameters:
   -----------------------
    config_name    - initial configuration file name (must be found in the current directory)
    solute_name(s) - solute species names (comma-delimited; must be found in the topology database)
    solute_atom(s) - number of atoms per distinct solute molecule, i.e. species (comma-delimited)

   ----------------------
    optional parameters:
   ----------------------
    c-ion_name(s)  - solute counter-ion names (comma-delimited; must be found in the topology database)
    salt_pairs_num - number of salt pairs to add (-1 => number of solute molecules;  def: 0)
    salt_ion_name1 - positive salt ion name (must be found in the topology database; def: NAT)
    salt_ion_name2 - negative salt ion name (must be found in the topology database; def: CLA)

   Command 'gmx-setup-multi.bsh -h' terminated with code 0

In our case we only need to specify the input configuration file generated above, provide the names of the components ``[DOPC,DPPC,CHL]`` and their atom numbers ``[138,130,74]``.

.. code-block:: ipython3

   !gmx-setup-multi config_DOPC-DPPC-CHL_mi19-19-2_mx88-84-70_frc33x33x33_ves_nmr1483_ml2x1.22x0.97_cr40A_dm6.5A_fxz_sb20A.gro [DOPC,DPPC,CHL] [138,130,74]

.. code-block:: text

   ////////////////////////////////////////////////////////////////////////////////
   //                                                                            //
   //   Workflow for creating Gromacs inputs for complex multicomponent systems //
   //   by Dr Andrey Brukhno - 2020-2025, Daresbury Laboratory, SCD, STFC, UKRI  //
   //                                                                            //
   ////////////////////////////////////////////////////////////////////////////////

   Requested solute name(s): [DOPC DPPC CHL] # 3
   Solute(s) atom number(s): [138 130 74] # 3
   Initially species C-ions: # 0 - [] # ( 0 )
   Species C-ions: # 0 - [] # ( 0 )

   Now creating topology template based on the parameters given ...

   Found molecule number(s): [494 494 495] <-> [DOPC DPPC CHL]
   Counter-ions to be added: [] <-> []
   Salt pairs to be added:   0 [NAT CLA]

   Summary of added ions: [] <- []:[]

   The solute will be solvated with 'TIP3' water model - standard in CHARMM FF.
   The task-name 'DOPC494-DPPC494-CHL495-wTIP3' will be used - more actions to follow.

   Template topology file has been generated!

   'config_DOPC-DPPC-CHL_mi19-19-2_mx88-84-70_frc33x33x33_ves_nmr1483_ml2x1.22x0.97_cr40A_dm6.5A_fxz_sb20A.gro' -> 'DOPC494-DPPC494-CHL495.gro'

   Now working on configuration file DOPC494-DPPC494-CHL495.gro ...

   ////////////////////////////////////////////////////////////////////////////////
   //                                                                            //
   //   Workflow for creating Gromacs inputs for a one-component solute system   //
   //   Adding ionic species and, optionally, solvent to initial configuration   //
   //   by Dr Andrey Brukhno - 2020-2025, Daresbury Laboratory, SCD, STFC, UKRI  //
   //                                                                            //
   ////////////////////////////////////////////////////////////////////////////////

   Adding solvent from template 'spc216.gro' : 'DOPC494-DPPC494-CHL495.gro' -> 'DOPC494-DPPC494-CHL495-wspce.gro'
   :-) GROMACS - gmx solvate, 2025.3 (-:

   Executable:   /usr/local/gromacs-2025.3/bin/gmx
   Data prefix:  /usr/local/gromacs-2025.3
   Working dir:  /home/user/shapespyer/examples/GMX_LIPS_VES
   Command line:
   gmx solvate -cp DOPC494-DPPC494-CHL495.gro -cs spc216.gro -o DOPC494-DPPC494-CHL495-wspce.gro

   Reading solute configuration
   Reading solvent configuration

   Initialising inter-atomic distances...

   WARNING: Masses and atomic (Van der Waals) radii will be guessed
   based on residue and atom names, since they could not be
   definitively assigned from the information in your input
   files. These guessed numbers might deviate from the mass
   and radius of the atom type. Please check the output
   files if necessary. Note, that this functionality may
   be removed in a future GROMACS version. Please, consider
   using another file format for your input.

   NOTE: From version 5.0 gmx solvate uses the Van der Waals radii
   from the source below. This means the results may be different
   compared to previous GROMACS versions.

   ++++ PLEASE READ AND CITE THE FOLLOWING REFERENCE ++++
   A. Bondi
   van der Waals Volumes and Radii
   J. Phys. Chem. (1964)
   DOI: 10.1021/j100785a001
   -------- -------- --- Thank You --- -------- --------

   Generating solvent configuration
   Will generate new solvent configuration of 13x13x13 boxes
   Solvent box contains 1332381 atoms in 444127 residues
   Removed 73632 solvent atoms due to solvent-solvent overlap
   Removed 163023 solvent atoms due to solute-solvent overlap
   Sorting configuration
   Found 1 molecule type:
   SOL (   3 atoms): 365242 residues
   Generated solvent containing 1095726 atoms in 365242 residues
   Writing generated configuration to DOPC494-DPPC494-CHL495-wspce.gro

   Output configuration contains 1264748 atoms in 366725 residues
   Volume                 :     12792.7 (nm^3)
   Density                :     976.557 (g/l)
   Number of solvent molecules:  365242

   GROMACS reminds you: "set: No match." (tcsh)

   renamed 'DOPC494-DPPC494-CHL495-wspce.gro' -> 'DOPC494-DPPC494-CHL495-wTIP3.gro'
   renamed 'DOPC494-DPPC494-CHL495-wTIP3.gro-bak' -> 'DOPC494-DPPC494-CHL495-wspce.gro'

   Command 'gmx-add-ions-solv.bsh DOPC494-DPPC494-CHL495 0 ./toppar/single-ions.gro SOLV' terminated with code 0

   Number of atoms in file 'DOPC494-DPPC494-CHL495-wTIP3.gro ' = 1264748
   Number of atoms in solutes = 138 * 494 + 130 * 494 + 74 * 495 = 169022
   Number of ions added = 0

   renamed 'template.top' -> 'DOPC494-DPPC494-CHL495-wTIP3.top'

   gmx-setup-multi.bsh : ALL DONE!

   Command 'gmx-setup-multi.bsh config_DOPC-DPPC-CHL_mi19-19-2_mx88-84-70_frc33x33x33_ves_nmr1483_ml2x1.22x0.97_cr40A_dm6.5A_fxz_sb20A.gro [DOPC,DPPC,CHL] [138,130,74]' terminated with code 0

Checking the files generated, you will find all the necessary inputs, except simulation parameter files with extension ``.mdp``, which are provided in subdirectory ``toppar``.

**NOTE:** One needs to copy the ``.mdp`` files from ``toppar`` to the pwd before the next step.

.. code-block:: ipython3

   # store the initial configuration away:
   !mv config* usr-out/

   # check the input files
   !cp toppar/*mdp ./

   !ls DOPC*

.. code-block:: text

   DOPC494-DPPC494-CHL495.gro	      DOPC494-DPPC494-CHL495-wTIP3-eq4.mdp
   DOPC494-DPPC494-CHL495-wspce.gro      DOPC494-DPPC494-CHL495-wTIP3-eq5.mdp
   DOPC494-DPPC494-CHL495-wTIP3-eq0.mdp  DOPC494-DPPC494-CHL495-wTIP3-eq6.mdp
   DOPC494-DPPC494-CHL495-wTIP3-eq1.mdp  DOPC494-DPPC494-CHL495-wTIP3.gro
   DOPC494-DPPC494-CHL495-wTIP3-eq2.mdp  DOPC494-DPPC494-CHL495-wTIP3.top
   DOPC494-DPPC494-CHL495-wTIP3-eq3.mdp

**NOTE:** All the input files have the same base-name ``DOPC494-DPPC494-CHL495-wTIP3`` with the component names appended by the corresponding molecule numbers in the order of appearance in the structure and completed with the water model name. The unified file naming makes simulation data bookkeeping more convenient.

3. Staged equilibration of the created system.
==============================================

When all the needed files are ready and present in the current directory, one can start a staged equilibration process (0-5 stages), similar how it was described in other tutorials (e.g. GMX_SDS_BALL):

0 - structure relaxation via energy minimisation

1 - very short NVT equilibration with restraints force constant 500 (kJ/mol)/nm^2,

2 - very short NPT equlibration with restraints force constant 300 (kJ/mol)/nm^2,

3, 4 and 5 NPT runs with progressively reduced strength of restraints, while increasing the simulation length.

**NOTE:** In our case we use so-called 'flat-bottom' restraints to maintain the overall vesicle shape during equlibration. You can check the restraints definitions in topology files: ``DOPC.itp``, ``DPPC.itp`` and ``CHL.itp``. For the restraints to work correctly, 'posres' configuration file needs to be generated, e.g. ``DOPC494-DPPC494-CHL495-wTIP3-eq1-posres.gro``, which is done automatically by ``gmx-equilibrate`` tool.

**NOTE:** To restrain more than one component in a multicomponent system, one has to provide an additional input file ``solutes-posres.txt`` with the following contents (specific to our case):

``DOPC|DPPC|CHL``

.. code-block:: ipython3

   # check the restraining force constants in (kJ/mol)/nm^2:
   !grep FC_LIP D*mdp

.. code-block:: text

   DOPC494-DPPC494-CHL495-wTIP3-eq0.mdp:;define                  = -DPOSRES -DPOSRES_FC_LIP=1000.0
   DOPC494-DPPC494-CHL495-wTIP3-eq1.mdp:define                  = -DPOSRES -DPOSRES_FC_LIP=500.0
   DOPC494-DPPC494-CHL495-wTIP3-eq2.mdp:define                  = -DPOSRES -DPOSRES_FC_LIP=300.0
   DOPC494-DPPC494-CHL495-wTIP3-eq3.mdp:define                  = -DPOSRES -DPOSRES_FC_LIP=200.0
   DOPC494-DPPC494-CHL495-wTIP3-eq4.mdp:define                  = -DPOSRES -DPOSRES_FC_LIP=100.0
   DOPC494-DPPC494-CHL495-wTIP3-eq5.mdp:define                  = -DPOSRES -DPOSRES_FC_LIP=50.0
   DOPC494-DPPC494-CHL495-wTIP3-eq6.mdp:define                  = -DPOSRES -DPOSRES_FC_LIP=20.0

.. code-block:: ipython3

   # check the simulation length (number of time steps):
   !grep nsteps D*mdp

.. code-block:: text

   DOPC494-DPPC494-CHL495-wTIP3-eq0.mdp:nsteps                  = 10000
   DOPC494-DPPC494-CHL495-wTIP3-eq1.mdp:nsteps                  = 25000
   DOPC494-DPPC494-CHL495-wTIP3-eq2.mdp:nsteps                  = 50000
   DOPC494-DPPC494-CHL495-wTIP3-eq3.mdp:nsteps                  = 100000
   DOPC494-DPPC494-CHL495-wTIP3-eq4.mdp:nsteps                  = 250000
   DOPC494-DPPC494-CHL495-wTIP3-eq5.mdp:nsteps                  = 500000
   DOPC494-DPPC494-CHL495-wTIP3-eq6.mdp:nsteps                  = 5000000

.. code-block:: ipython3

   # check the MD timestep (ps):
   !grep dt D*mdp

.. code-block:: text

   DOPC494-DPPC494-CHL495-wTIP3-eq1.mdp:dt                      = 0.001
   DOPC494-DPPC494-CHL495-wTIP3-eq2.mdp:dt                      = 0.001
   DOPC494-DPPC494-CHL495-wTIP3-eq3.mdp:dt                      = 0.002
   DOPC494-DPPC494-CHL495-wTIP3-eq4.mdp:dt                      = 0.002
   DOPC494-DPPC494-CHL495-wTIP3-eq5.mdp:dt                      = 0.002
   DOPC494-DPPC494-CHL495-wTIP3-eq6.mdp:dt                      = 0.002

.. code-block:: ipython3

   # copy solutes-posres.txt
   !cp inp/solutes-posres.txt ./
   !cat solutes-posres.txt

.. code-block:: text

   DOPC|DPPC|CHL

**DO NOT** run the following command within Jupyter-notebook, as it may not work or may take a few hours (or even longer than a day) to complete!

``$ nohup gmx-equilibrate DOPC494-DPPC494-CHL495-wTIP3 0 6 8``

Upon completion, you should find subdirectories ``eq0``, ``eq1``, ... ``eq6``, each containing all the input and output files for the respective stage.

**NOTE:** To minimise the disk footprint of this tutorial, we do not provide all the outputs here! Instead, we only include ``eq5`` - the outputs for stage 5 with a reduced trajectory ``DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5.xtc`` without water and containing every 5-th frame of the original trajectory (20 frames in total). To be able to run analysis on the provided data in ``ref-equil/eq5``, uncompress the archive:

``tar -xvJf ref-equil.tar.xz``

.. code-block:: ipython3

   # uncomment to use the data from ref-equil/eq5
   %cp -rf ref-equil/eq5 ./
   # change to eq5
   %cd eq5

   !ls

.. code-block:: text

   /home/user/shapespyer/examples/GMX_LIPS_VES/eq5
   ana-traj-clust-CHL_dmax1.6-0.7nm
   ana-traj-clust-CHL_dmax1.6-0.8nm
   ana-traj-clust-DOPC_dmax1.6-0.7nm
   ana-traj-clust-DPPC_dmax1.6-0.7nm
   ana-traj-dens-ALL
   DOPC494-DPPC494-CHL495-nowTIP3-eq5.gro
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5.dcd
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5.xtc
   DOPC494-DPPC494-CHL495-wTIP3-eq5.edr
   DOPC494-DPPC494-CHL495-wTIP3-eq5.gro
   DOPC494-DPPC494-CHL495-wTIP3-eq5.mdp
   DOPC494-DPPC494-CHL495-wTIP3-eq5.ndx
   DOPC494-DPPC494-CHL495-wTIP3-eq5.top
   DOPC494-DPPC494-CHL495-wTIP3-eq5.tpr

4. Post-simulation analysis
===========================

In addition to the per-configuration analysis tools described in other tutorials, Shapespyer provides a more versatile tool ``ana-trajectory`` (invoking ``scripts/ana_trajectory.py``) for collecting statistics over an entire simulation trajectory.

**NTOE:** Before using this tool, one needs to convert the Gromacs ``.xtc`` trajectory into ``.dcd`` format. This can be done in two ways:

1. By loading ``.xtc`` file in VMD and then storing the coordinates in a ``.dcd`` file (``Save coordinates`` in the VMD ``File`` menu).

2. Alternatively, one can load the ``.xtc`` file in MDTraj and then save it in ``.dcd`` format.

Check the ``ana-trajectory`` help page:

.. code-block:: ipython3

   !ana-trajectory -h

.. code-block:: text

   usage: ana-trajectory [-v] -i <INP> -r <REF> [-o <OUT>] -d <DNAMES> [--snames <SNAMES>] [--rnames <SNAMES>] [extra options]

   Calculate densities for an atomistic or coarse-grain molecular system

   options:
     -h, --help            show this help message and exit
     -v, --verbose         Enable verbose output for debugging
     -i INP, --inp INP     Path to the input trajectory file (*.dcd)
     -r REF, --ref REF     Path to the reference structure file (*.gro|*.pdb) if
                           coarse-graining input trajectory (option --cg)
     -o OUT, --out OUT     Path to the output CG trajectory file (*.dcd)
     -b BEGIN, --begin BEGIN
                           Index of first frame to take from trajectory {0*}
     -q FREQ, --freq FREQ  Frequency of frames taken from trajectory (stride)
                           {1*}
     -d DTYPES, --dtypes DTYPES
                           List of density types {hist,nden,mden,nsld;
                           'mden,nsld'*}; if skipped, no density calculations are
                           performed.
     --rnames RNAMES       List of solute residues to read from trajectory and
                           include in density analysis {*}. Use '--wname' option
                           to add water for density analysis. In the latter case
                           only the list of solutes is used for centering the
                           system at the origin.
     -s SNAMES, --snames SNAMES
                           List of solute residues to include in sub-cluster
                           analysis {*} (only used if `--dmax` specifies two
                           values).
     --dmax DMAX           Max distance (nm) for global neighbour/cluster search
                           used for centering the system at the origin {1.5*}.
                           Giving two values (e.g. '1.6,0.6' or '[1.6,0.6]')
                           invokes sub-cluster analysis for residues from '--
                           snames' list.
     --clustout            Flag to output configurations for largest internal and
                           external clusters (only used if `--dmax` specifies two
                           values).
     -z ZBIN, --zbin ZBIN  Z-bin size {-1*}, if greater than zero then
                           Z-densities are calculated
     -g GRID, --grid GRID  List of floats for R-grid: [min,max,bin] {*}
     --origin ORIGIN       List of floats for origin: [X_o,Y_o,Z_o] {[0.,0.,0.]*}
     -c, --cg              Flag to turn coarse-graining on
     -m MAP, --map MAP     Path to .map AA-CG mapping file
     -t ITP, --itp ITP     Path to .itp topology file (requires --map)
     -j JSON, --json JSON  Path to .json AA-CG mapping file
     -w WNAME, --wname WNAME
                           Water residue name {*}
     -p WNMAP, --wnmap WNMAP
                           Number of water molecules per CG bead {4*}
     -n WNMAX, --wnmax WNMAX
                           Max number of molecules for water neighbour search
                           {8*}
     --wdmax WDMAX         Max distance (nm) for water neighbour search {0.47*}

   End of help (nothing done)

Calculation of radial densities.
--------------------------------

``ana-trajectory`` tool allows for calculating radial density profiles of the following types:

- **hist** - bare histograms (number of hits in each bin)

- **nden** - number densities (number of hits scaled by the bin volume)

- **mden** - mass densities

- **nsld** - scattering length densities

The following density contributions are collected in one go:

- atomic contributions (suffix ``ATOM`` in output data file names)

- united-atom groups contributions (suffix ``UAGR``)

- molecule COMs (suffix ``MCOM``)

**NOTE:** The densities are only calculated when option ``--dtypes`` is used with non-empty list of density types, e.g. ``--dtypes=[nden,mden]``.

**NOTE:** Calculation of radial densities only makes sense when the overall solutes' distribution is expected to be largely spherically symmetric (e.g. for a micelle or a vescile). However, even in this case, the aggregate moves during simulation and its center of mass (COM) cannot be expected to stay in the center of the simulation box (CSB). Therefore, before each round of collecting statistics into histograms, one has to translate the aggregate so its COM coincides with CSB. This is automatically done for all solutes specified by option ``--rnames``, which is achieved by a global neighbour-list / cluster search followed by placing the COM of the largest cluster at the center of the box (after unwrapping the periodic boundary conditions (PBC) for all molecules in the system, i.e. restoring all PBC-wrapped bonds in the molecules).

Cluster analysis.
-----------------

``ana-trajectory`` tool can also be used for solute-wise (sub-)cluster analysis if two (comma-delimited) values are fed to ``--dmax`` option, e.g. ``--dmax=[1.6,0.7]``, where the second value is a cutoff in neighbourlist/cluster search for the solute(s) specified by option ``--snames``.

**NOTE:** The (sub-)sluster search is only invoked when the second value in ``--dmax`` option is combined with the non-empty solute names fed to option ``--snames``, e.g. ``--snames=[DPPC,CHL] --dmax=[1.6,0.7]``.

**NOTE:** If flag ``--clustout`` is included, the largest clusters found in **internal and external layers (leaflets)** in each frame are saved in .gro files, which can be used for visual inspection in VMD.

Below we illustrate the usage of the tool.

**NOTE:** Each run of ``ana-trajectory`` may take a few minutes to finish, so please be patient.

4.1 Density profiles
--------------------

We can get all the density and SLD profiles at once:

.. code-block:: ipython3

   !ana-trajectory -i DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5.dcd -r DOPC494-DPPC494-CHL495-nowTIP3-eq5.gro --rnames='DOPC,DPPC,CHL' -d [nden,mden,nsld] -g [0.0,12.0,0.1] 2>&1 > ana-traj_OPC494-DPPC494-CHL495-nowTIP3-eq5_skip5.log

Have a look at the data files that have been created:

.. code-block:: ipython3

   !ls *dat

.. code-block:: text

   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_cell_evol.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_C_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_C_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_C_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_C_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_H_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_H_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_H_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_H_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_N_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_N_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_N_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_O_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_O_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_O_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_O_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_P_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_P_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_P_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOMS_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_C_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_C_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_C_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_C_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_CH1_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_CH1_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_CH1_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_CH1_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_CH2_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_CH2_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_CH2_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_CH2_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_CH3_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_CH3_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_CH3_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_CH3_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_N_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_N_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_N_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_O_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_O_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_O_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_OH1_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_OH1_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_P_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_P_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_P_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGRS_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_C_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_C_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_C_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_C_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_H_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_H_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_H_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_H_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_N_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_N_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_N_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_O_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_O_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_O_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_O_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_P_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_P_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_P_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_MCOM_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_MCOM_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_MCOM_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_C_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_C_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_C_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_C_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH1_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH1_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH1_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH1_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH2_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH2_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH2_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH2_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH3_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH3_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH3_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH3_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_N_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_N_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_N_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_O_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_O_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_O_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_OH1_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_OH1_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_P_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_P_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_P_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_C_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_C_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_C_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_C_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_H_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_H_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_H_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_H_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_N_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_N_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_N_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_O_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_O_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_O_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_O_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_P_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_P_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_P_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOMS_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_C_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_C_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_C_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_C_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_CH1_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_CH1_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_CH1_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_CH1_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_CH2_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_CH2_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_CH2_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_CH2_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_CH3_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_CH3_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_CH3_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_CH3_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_N_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_N_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_N_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_O_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_O_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_O_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_OH1_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_OH1_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_P_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_P_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_P_DPPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGRS_avr.dat

We can filter contributions of a particulat solute:

.. code-block:: ipython3

   !ls *_DOPC*dat

.. code-block:: text

   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_C_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_H_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_N_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_O_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_P_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_C_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_CH1_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_CH2_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_CH3_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_N_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_O_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_P_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_C_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_H_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_N_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_O_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_P_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_MCOM_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_C_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH1_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH2_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH3_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_N_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_O_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_P_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_C_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_H_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_N_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_O_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_P_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_C_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_CH1_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_CH2_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_CH3_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_N_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_O_DOPC_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_P_DOPC_avr.dat

Let us plot the number density for atoms N, O and UA groups for CH2, CH3 and COM of DOPC:

.. code-block:: ipython3

   N = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_N_DOPC_avr.dat", comments=("@", "#") ,unpack=True)
   O = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_O_DOPC_avr.dat", comments=("@", "#") ,unpack=True)
   CH2 = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH2_DOPC_avr.dat", comments=("@", "#") ,unpack=True)
   CH3 = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH3_DOPC_avr.dat", comments=("@", "#") ,unpack=True)
   COM = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_MCOM_DOPC_avr.dat", comments=("@", "#") ,unpack=True)

   x = [N[0], O[0], CH2[0], CH3[0], COM[0]]
   y = [N[1], O[1], CH2[1], CH3[1], COM[1]]
   #y = [SO4[1], CH2[1], CH3[1], H2O[1], ALL[1]]
   l = ['N_DOPC', 'O_DOPC', 'CH2_DOPC', 'CH3_DOPC', 'COM_DOPC']

   plt.figure(figsize=(8,6))

   for i in range(len(x)):
       plt.plot(x[i], y[i], '.-', label=l[i])

   plt.title("Number densitites for DOPC in a DOPC-DPPC-CHL vesicle - stage eq5", size=12)
   plt.xlabel("R / nm")
   plt.ylabel("density")
   #plt.legend(loc="upper center")
   plt.legend(loc="upper left")

   plt.show()

.. image:: images/GMX_LIPS_VES_Tutorial_output_01.png
   :alt: No description has been provided for this image

Let us plot the number density for atoms N, O and UA groups CH2, CH3 and COM of DPPC:

.. code-block:: ipython3

   N = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_N_DPPC_avr.dat", comments=("@", "#") ,unpack=True)
   O = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_O_DPPC_avr.dat", comments=("@", "#") ,unpack=True)
   CH2 = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH2_DPPC_avr.dat", comments=("@", "#") ,unpack=True)
   CH3 = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH3_DPPC_avr.dat", comments=("@", "#") ,unpack=True)
   COM = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_MCOM_DPPC_avr.dat", comments=("@", "#") ,unpack=True)

   x = [N[0], O[0], CH2[0], CH3[0], COM[0]]
   y = [N[1], O[1], CH2[1], CH3[1], COM[1]]
   #y = [SO4[1], CH2[1], CH3[1], H2O[1], ALL[1]]
   l = ['N_DPPC', 'O_DPPC', 'CH2_DPPC', 'CH3_DPPC', 'COM_DPPC']

   plt.figure(figsize=(8,6))

   for i in range(len(x)):
       plt.plot(x[i], y[i], '.-', label=l[i])

   plt.title("Number densities for DPPC in a DOPC-DPPC-CHL vesicle - stage eq5", size=12)
   plt.xlabel("R / nm")
   plt.ylabel("density")
   #plt.legend(loc="upper center")
   plt.legend(loc="upper left")

   plt.show()

.. image:: images/GMX_LIPS_VES_Tutorial_output_02.png
   :alt: No description has been provided for this image

Now filter contributions of Cholesterol:

.. code-block:: ipython3

   !ls *_CHL*dat

.. code-block:: text

   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_C_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_H_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_ATOM_O_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_C_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_CH1_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_CH2_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_CH3_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_mden_UAGR_OH1_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_C_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_H_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_O_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_MCOM_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_C_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH1_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH2_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH3_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_OH1_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_C_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_H_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOM_O_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_C_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_CH1_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_CH2_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_CH3_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGR_OH1_CHL_avr.dat

Let us plot the number density for UA groups OH, CH2, CH3 and COM of Cholesterol:

.. code-block:: ipython3

   #N = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_N_DPPC_avr.dat", comments=("@", "#") ,unpack=True)
   O = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_O_CHL_avr.dat", comments=("@", "#") ,unpack=True)
   OH = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_OH1_CHL_avr.dat", comments=("@", "#") ,unpack=True)
   CH2 = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH2_CHL_avr.dat", comments=("@", "#") ,unpack=True)
   CH3 = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH3_CHL_avr.dat", comments=("@", "#") ,unpack=True)
   COM = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_MCOM_CHL_avr.dat", comments=("@", "#") ,unpack=True)

   #x = [O[0], OH[0], CH2[0], CH3[0], COM[0]]
   #y = [O[1], OH[1], CH2[1], CH3[1], COM[1]]
   #l = ['O_CHL', 'OH_CHL', 'CH2_CHL', 'CH3_CHL', 'COM_CHL']
   x = [OH[0], CH2[0], CH3[0], COM[0]]
   y = [OH[1], CH2[1], CH3[1], COM[1]]
   l = ['OH_CHL', 'CH2_CHL', 'CH3_CHL', 'COM_CHL']

   plt.figure(figsize=(8,6))

   for i in range(len(x)):
       plt.plot(x[i], y[i], '.-', label=l[i])

   plt.title("Number densities for CHL in a DOPC-DPPC-CHL vesicle - stage eq5", size=12)
   plt.xlabel("R / nm")
   plt.ylabel("density")
   #plt.legend(loc="upper center")
   plt.legend(loc="upper left")

   plt.show()

.. image:: images/GMX_LIPS_VES_Tutorial_output_03.png
   :alt: No description has been provided for this image

Let's have a look at the overall scattering length density (SLD) for atoms and UA groups.

.. code-block:: ipython3

   !ls *_nsld_ATOMS*.dat *_nsld_UAGRS*dat

.. code-block:: text

   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOMS_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGRS_avr.dat

.. code-block:: ipython3

   #N = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_ATOM_N_DPPC_avr.dat", comments=("@", "#") ,unpack=True)
   ATOMS = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_ATOMS_avr.dat", comments=("@", "#") ,unpack=True)
   UAGRS = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nsld_UAGRS_avr.dat", comments=("@", "#") ,unpack=True)
   #CH2 = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH2_DPPC_avr.dat", comments=("@", "#") ,unpack=True)
   #CH3 = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_UAGR_CH3_DPPC_avr.dat", comments=("@", "#") ,unpack=True)
   #COM = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_nden_MCOM_DPPC_avr.dat", comments=("@", "#") ,unpack=True)

   #x = [O[0], OH[0], CH2[0], CH3[0], COM[0]]
   #y = [O[1], OH[1], CH2[1], CH3[1], COM[1]]
   #l = ['O_CHL', 'OH_CHL', 'CH2_CHL', 'CH3_CHL', 'COM_CHL']
   x = [ATOMS[0], UAGRS[0]]
   y = [ATOMS[1], UAGRS[1]]
   l = ['ATOMS_ALL', 'UAGRS_ALL']

   plt.figure(figsize=(8,6))

   for i in range(len(x)):
       plt.plot(x[i], y[i], '.-', label=l[i])

   plt.title("SLD profiles for DOPC-DPPC-CHL vesicle - stage eq5", size=12)
   plt.xlabel("R / nm")
   plt.ylabel("N_SLD")
   #plt.legend(loc="upper center")
   plt.legend(loc="upper left")

   plt.show()

.. image:: images/GMX_LIPS_VES_Tutorial_output_04.png
   :alt: No description has been provided for this image

.. code-block:: ipython3

   # Clean it up in eq5 (alternatively create a subdir and move the data files there):
   !mkdir usr-ana-dens-ALL
   !mv *dat *frm* ana-trajectory.log usr-ana-dens-ALL/
   #!rm *dat *frm* ana-trajectory.log

   !ls 

.. code-block:: text

   analysis-prev
   ana-traj_OPC494-DPPC494-CHL495-nowTIP3-eq5_skip5.log
   DOPC494-DPPC494-CHL495-nowTIP3-eq5.gro
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5.dcd
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5.xtc
   DOPC494-DPPC494-CHL495-wTIP3-eq5.edr
   DOPC494-DPPC494-CHL495-wTIP3-eq5.gro
   DOPC494-DPPC494-CHL495-wTIP3-eq5.mdp
   DOPC494-DPPC494-CHL495-wTIP3-eq5.ndx
   DOPC494-DPPC494-CHL495-wTIP3-eq5.top
   DOPC494-DPPC494-CHL495-wTIP3-eq5.tpr
   usr-ana-dens-ALL

4.2 Cluster analysis
--------------------

Let us now run the cluster analysis for Cholesterol (as the most likely to segregate):

**NOTE:** Using option ``--snames``, one can specify any combination of species given in ``--rnames`` list, e.g. perform cluster analysis for a single solute at a time.

.. code-block:: ipython3

   !ana-trajectory -i DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5.dcd -r DOPC494-DPPC494-CHL495-nowTIP3-eq5.gro --snames [CHL] --rnames='DOPC,DPPC,CHL' --dmax=[1.6,0.8] 2>&1 > ana-traj_OPC494-DPPC494-CHL495-nowTIP3-eq5_skip5.log

Check the files we got now:

.. code-block:: ipython3

   # uncomment for a fresh run!
   #!mkdir ana-traj-clust-CHL_dmax1.6-0.8nm/
   #mv *dat *frm*gro ana-trajectory.log ana-traj-clust-CHL_dmax1.6-0.8nm/

   !ls *.dat *frm*

.. code-block:: text

   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_dmax1.6-0.8_hcls_ext_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_dmax1.6-0.8_hcls_int_CHL_avr.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_dmax1.6-0.8_xcls_ext_CHL_evol.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_dmax1.6-0.8_xcls_int_CHL_evol.dat
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_frm0_org.gro
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_frm20_org.gro

**NOTE**: On each run of ``ana-trajectory``, in addition to the data files, two configuration (.gro) files are generated where the overall strucuture (vesicle) COM is placed at the center of the simulation box: for the initial and final frames (note that water is removed!). These can be used for visual inspection and further analysis with the per-frame tools.

Let us plot the evolution of the Cholesterol largest cluster size for the *internal* and *external* leaflets:

.. code-block:: ipython3

   INT = np.loadtxt("ana-traj-clust-CHL_dmax1.6-0.8nm/DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_dmax1.6-0.8_xcls_int_CHL_evol.dat", comments=("@", "#") ,unpack=True)
   EXT = np.loadtxt("ana-traj-clust-CHL_dmax1.6-0.8nm/DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_dmax1.6-0.8_xcls_ext_CHL_evol.dat", comments=("@", "#") ,unpack=True)
   #INT = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_dmax1.6-0.8_xcls_int_CHL_evol.dat", comments=("@", "#") ,unpack=True)
   #EXT = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_dmax1.6-0.8_xcls_ext_CHL_evol.dat", comments=("@", "#") ,unpack=True)

   x = [INT[0], EXT[0]]
   y = [INT[1], EXT[1]]
   l = ['Internal_CHL', 'External_CHL']

   plt.figure(figsize=(8,6))

   for i in range(len(x)):
       plt.plot(x[i], y[i], '.-', label=l[i])

   plt.title("Cholesterol largest cluster size - stage eq5", size=12)
   plt.xlabel("Frame index")
   plt.ylabel("Cluster size")
   #plt.legend(loc="upper center")
   plt.legend(loc="upper left")

   plt.show()

.. image:: images/GMX_LIPS_VES_Tutorial_output_05.png
   :alt: No description has been provided for this image

Let us also plot the distributions of the Cholesterol cluster sizes for the *internal* and *external* leaflets:

.. code-block:: ipython3

   INT = np.loadtxt("ana-traj-clust-CHL_dmax1.6-0.8nm/DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_dmax1.6-0.8_hcls_int_CHL_avr.dat", comments=("@", "#") ,unpack=True)
   EXT = np.loadtxt("ana-traj-clust-CHL_dmax1.6-0.8nm/DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_dmax1.6-0.8_hcls_ext_CHL_avr.dat", comments=("@", "#") ,unpack=True)
   #INT = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_dmax1.6-0.8_hcls_int_CHL_avr.dat", comments=("@", "#") ,unpack=True)
   #EXT = np.loadtxt("DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_dmax1.6-0.8_hcls_ext_CHL_avr.dat", comments=("@", "#") ,unpack=True)

   x = [INT[0], EXT[0]]
   y = [INT[1], EXT[1]]
   l = ['Internal_CHL', 'External_CHL']

   plt.figure(figsize=(8,6))

   for i in range(len(x)):
       plt.plot(x[i], y[i], '.-', label=l[i])

   plt.title("Cholesterol cluster size population - stage eq5", size=12)
   plt.xlabel("cluster size")
   plt.ylabel("population")
   #plt.legend(loc="upper center")
   plt.legend(loc="upper left")

   plt.show()

.. image:: images/GMX_LIPS_VES_Tutorial_output_06.png
   :alt: No description has been provided for this image

.. code-block:: ipython3

   # Clean it up in eq5 (alternatively create a subdir and move the data files there):
   #!mkdir usr-ana-clust-CHL
   #!mv *dat *frm* ana-trajectory.log usr-ana-clust-CHL/
   !rm *dat *frm* ana-trajectory.log

   !ls 

.. code-block:: text

   ana-traj-clust-CHL_dmax1.6-0.7nm
   ana-traj-clust-CHL_dmax1.6-0.8nm
   ana-traj-clust-DOPC_dmax1.6-0.7nm
   ana-traj-clust-DPPC_dmax1.6-0.7nm
   ana-traj-dens-ALL
   ana-traj_OPC494-DPPC494-CHL495-nowTIP3-eq5_skip5.log
   DOPC494-DPPC494-CHL495-nowTIP3-eq5.gro
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5.dcd
   DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5.xtc
   DOPC494-DPPC494-CHL495-wTIP3-eq5.edr
   DOPC494-DPPC494-CHL495-wTIP3-eq5.gro
   DOPC494-DPPC494-CHL495-wTIP3-eq5.mdp
   DOPC494-DPPC494-CHL495-wTIP3-eq5.ndx
   DOPC494-DPPC494-CHL495-wTIP3-eq5.top
   DOPC494-DPPC494-CHL495-wTIP3-eq5.tpr

In the analysis above we used relatively large cutoff (0.8 nm) in cluster search for Cholesterol. Let us reduce it to 0.7 nm!

You can either amend the last ``ana-trajectory`` command above or run it in a terminal feeding the second ``--dmax`` value of 0.7:

``ana-trajectory -i DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5.dcd -r DOPC494-DPPC494-CHL495-nowTIP3-eq5.gro --snames [DOPC,DPPC,CHL] --rnames='CHL' --dmax=[1.6,0.7] 2>&1 > ana-traj_OPC494-DPPC494-CHL495-nowTIP3-eq5_skip5.log``

Below we will use the reference data in ``ref-equil/eq5/ana-traj-clust-CHL_dmax1.6-0.7nm/``.

.. code-block:: ipython3

   INT = np.loadtxt("ana-traj-clust-CHL_dmax1.6-0.7nm/DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_dmax1.6-0.7_xcls_int_CHL_evol.dat", comments=("@", "#") ,unpack=True)
   EXT = np.loadtxt("ana-traj-clust-CHL_dmax1.6-0.7nm/DOPC494-DPPC494-CHL495-nowTIP3-eq5_skip5_dmax1.6-0.7_xcls_ext_CHL_evol.dat", comments=("@", "#") ,unpack=True)

   x = [INT[0], EXT[0]]
   y = [INT[1], EXT[1]]
   l = ['Internal_CHL', 'External_CHL']

   plt.figure(figsize=(8,6))

   for i in range(len(x)):
       plt.plot(x[i], y[i], '.-', label=l[i])

   plt.title("Cholesterol largest cluster size - stage eq5", size=12)
   plt.xlabel("Frame index")
   plt.ylabel("cluster size")
   #plt.legend(loc="upper center")
   plt.legend(loc="upper left")

   plt.show()

.. image:: images/GMX_LIPS_VES_Tutorial_output_07.png
   :alt: No description has been provided for this image

We see that the clusters forming in the outer leaflet are considerably larger than those in the inner leaflet. Clearly there must be a difference in diffusion and segregation behaviour between the two leaflets. However, this trend may change later in production simulations.

One can do similar calculations for DOPC and DPPC clusters, see the results provided in ``ana-traj-clust*`` subdirectories in ``ref-equil/eq5/``.
