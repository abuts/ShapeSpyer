NAMD tutorial for mixed bi- and mono-layers
===========================================

**NOTE:** Before attempting to follow this tutorial, please make sure that the necessary packages are installed in their environment: numpy, matplotlib, nglview, ipywidgets. The Shapespyer installation instructions can be found here: `https://simnavi.gitlab.io/shapespyer.io/installation.html <https://simnavi.gitlab.io/shapespyer.io/installation.html>`__

In this tutorial, we will expand on the previous POPC bilayer tutorial, to show how with Shapespyer it is possible to create biologically relevant mixture of different lipids in various fractions, in a bilayer and also a monolayer shape. Lipid monolayers serve as simplified models of biological membranes, providing a controlled environment to study lipid packing, molecular interactions, and interfacial behavior relevant to cell membranes and pulmonary surfactants. Simulating such monolayers allows us to link molecular-level structure and dynamics with experimentally measurable surface properties.

We will provide a few examples. We assume that you have already completed the Prerequisites section from the POPC bilayer tutorial. We will import the necessary modules again.

.. code-block:: ipython3

   #import os
   # visualisation
   import nglview as nv
   from nglview import NGLWidget
   from nglview.datafiles import PDB
   # math and plotting tools
   import numpy as np
   #import matplotlib.pyplot as plt
   # layout control
   from ipywidgets import Layout, Box

   box_layout = Layout(display='flex',
                       flex_flow='column',
                       width='100%') #save the box_layout for all visualisations

Generating a 3:1 POPC-POPG bilayer using shape tool
---------------------------------------------------

A POPE:POPG (3:1) bilayer composition is widely used as a model for bacterial inner membranes, capturing their high content of zwitterionic phosphatidylethanolamine (PE) and anionic phosphatidylglycerol (PG), which together reproduce the charge balance, packing density, and curvature tendencies typical of E. coli and other Gram-negative bacteria. In simulations, the POPE:POPG (3:1) bilayer is therefore commonly used to model bacterial membranes, particularly in studies of antimicrobial peptides, membrane-active drugs, and protein–lipid interactions, offering a balance between realism and computational tractability.

A sample coordinate file is provided ("inp_POPE-POPG.pdb"). This can be used as input for shape script to generate a 3D configuration of the POPE-POPG bilayer.

Let us check the contents of this file to look at its format:

.. code-block:: ipython3

   #!cat inp/POPE1-POPG1.pdb
   !echo "$(grep -v HEADER inp/POPE1-POPG1.pdb | grep -c -E 'POPE|POPG') atoms in total"
   !echo --
   !head -n 6 inp/POPE1-POPG1.pdb
   !grep -B 4 -m 5 POPG inp/POPE1-POPG1.pdb | grep -v HEADER 
   !echo --
   !grep POPG inp/POPE1-POPG1.pdb | tail -n 4

.. code-block:: text

   252 atoms in total
   --
   HEADER    POPE, POPG template molecule coordinates
   REMARK
   ATOM      1  N   POPEX   1      57.909 -54.403 -20.611  1.00  0.00      MEMB  
   ATOM      2  HN1 POPEX   1      58.461 -53.616 -20.213  1.00  0.00      MEMB  
   ATOM      3  HN2 POPEX   1      58.508 -54.759 -21.383  1.00  0.00      MEMB  
   ATOM      4  HN3 POPEX   1      56.908 -54.166 -20.767  1.00  0.00      MEMB  
   --
   ATOM    122 C316 POPEX   1      57.357 -51.356   0.652  1.00  0.00      MEMB  
   ATOM    123 H16X POPEX   1      57.012 -50.685   1.467  1.00  0.00      MEMB  
   ATOM    124 H16Y POPEX   1      56.599 -52.167   0.640  1.00  0.00      MEMB  
   ATOM    125 H16Z POPEX   1      57.515 -50.791  -0.292  1.00  0.00      MEMB  
   ATOM      1  C13 POPGX   2     -56.587 -55.832 -21.434  1.00  0.00      MEMB  
   ATOM      2 H13A POPGX   2     -56.602 -54.772 -21.765  1.00  0.00      MEMB  
   ATOM      3 H13B POPGX   2     -56.845 -56.352 -22.381  1.00  0.00      MEMB  
   ATOM      4  OC3 POPGX   2     -57.600 -56.084 -20.490  1.00  0.00      MEMB  
   --
   ATOM    124 C316 POPGX   2     -56.328 -54.425   3.165  1.00  0.00      MEMB  
   ATOM    125 H16X POPGX   2     -56.351 -54.037   4.206  1.00  0.00      MEMB  
   ATOM    126 H16Y POPGX   2     -56.132 -53.630   2.413  1.00  0.00      MEMB  
   ATOM    127 H16Z POPGX   2     -55.556 -55.219   3.075  1.00  0.00      MEMB  

It is a single PDB containing the two required lipid types one after the other, with different residue number (POPE=1, POPG=2). Coordinates do not matter, they will be taken care of internally (see image created with NGL viewer below):

.. code-block:: ipython3

   view = nv.show_structure_file('inp/POPE1-POPG1.pdb')
   view.control.spin([0, -0.7071, 0.7071], np.pi)
   view

.. code-block:: text

   NGLWidget()

We will see later that we can use any pdb file containing POPE and POPG along with anything else, provided each lipid has a different residue number.

Generating a 3:1 POPE:POPG bilayer using shape tool
---------------------------------------------------

Let's look again at the relevant options in shape by running its help feature:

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
                           create {ring*/rod/ball/ves/lat/lat2/lat3/smiles/dens}
     -s STYPE, --stype STYPE
                           geometrical shape to create
                           {ring*/rod/ball/ves/lat/lat2/lat3/smiles/dens}
     -f FILL, --fill FILL  type of molecules' placement for filling in the shape
                           {rings*/area/fibo/mesh}
     -l LRING, --lring LRING
                           number of molecules in the largest ring within the
                           output structure (>9) {0*}
     -t TURNS, --turns TURNS
                           number of full turns in a 'rod', i.e. stack of rings,
                           or a band spiral (>0) {0*}
     -n NMOLS, --nmols NMOLS
                           number of molecules in the (inner) ball for 'ball' or
                           'ves' structures (>9) {0*}
     --layers LAYERS       number of (mono-)layers in the output 'ves' structure
                           and scaling factors for dmin and layer radii {1*}
     --nside NSIDE         number of molecules on the side of a bilayer
     --zsep ZSEP           xy distance between molecules in a bilayer
     -m MOLIDS, --molids MOLIDS
                           list of molecule (residue) indices to pick up from
                           input {1*}; example: '1,3'
     --rnames RNAMES       DEPRECATED. Use --resnames instead. list of residue
                           (molecule) names to pick up from input {ANY*};
                           example: 'SDS,CTAB'
     -r RESNAMES, --resnames RESNAMES
                           list of residue (molecule) names to pick up from input
                           {ANY*}; example: 'SDS,CTAB'
     -c CAVR, --cavr CAVR  DEPRECATED. Use --rmin instead. radius of internal
                           cavity in the centre of the generated structure {0.25*
                           nm}
     --rmin RMIN           radius of internal cavity in the centre of the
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
     --frc FRC             DEPRECATED (use --fracs instead) average fractions of
                           the compounds in the structure; example: [0.4,0.6]
     --fracs FRACS         average fractions of the compounds in the structure;
                           example: [0.4,0.6]
     --mint MINT           'interior' atom indices (one per input species),
                           closer to the centre {1*}; example: '41,40'
     --mext MEXT           'exterior' atom indices (one per input species),
                           farther from the centre {2*}; example: '0,16'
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

In this case, we will use the following options:

- **dio** : The option specifies two directories (folders) where to (i) find input configuration files and (o) store output configuration files; in this case, it will look for input and output in the same directory

- **-i** : provides the name of the input file with the template coordinates of POPE and POPG molecules;

- **-o** : base-name of the output file that will contain the coordinates of all the generated molecules placed in the requested (bilayer) configuration;

- **-x** : extension (format) of the output file

- **-s** stands for the shape specification, which takes bilayer as an argument in this case;

- **-r** stands for the residue name(s) to be found and matched in the input configuration file (POPE and POPG in this case);

- **--nside** : number of POPC molecules to be repeated on each side of the membrane

- **--origin cog** : the center of geometry of the bilayer will be placed at the origin (0, 0, 0)

- **--frc [0.75,0.25]** : indicates the fraction of each component throughout the bilayer (3:1).

We use therefore the following command:

.. code-block:: ipython3

   !shape --dio=inp,. -i POPE1-POPG1.pdb -o config -x .pdb --shape="bilayer" -r 'POPE,POPG' --nside 10 --origin cog  --frc [0.75,0.25] > shape.log
   !ls -rt *log

.. code-block:: text

   config_POPE-POPG_frc75x25_bilayer_ns10_zs0A.pdb.log

**NOTE:** The command given above will output information about the progress made by the script into a log file with the same base name as the main output (i.e. **.pdb** configuration file) appended by extension **.log**.

Let us visualise the generated bilayer structure (``config_POPE-POPG_frc75x25_bilayer_ns10_zsep0A.pdb``) in NGL Viewer:

.. code-block:: ipython3

   view = nv.show_structure_file('config_POPE-POPG_frc75x25_bilayer_ns10_zs0A.pdb', gui=True)
   # view.gui_style = "NGL"
   view.control.spin([0, 0.7071, 0.7071], np.pi)
   view

.. code-block:: text

   NGLWidget()

**NOTE:** With the parameter ``gui=True`` in the ``view`` API as the second argument for ``nv.show_structure_file()`` call, the default (demo) **IPyWidgets GUI** should pop up, providing the user with handy controls to manipulate the visualisation properties. If this does not work on your system, uncomment the next line by removing the hash symbol ``#``, in which case the native **NGL GUI** will be loaded.

For the generation of the bilayer topology, solvation, ionization and simulation steps please refer to the POPC bilayer tutorial.

Other examples
--------------

It is possible, with the same principles, to build any kind of biologically relevant lipid mixture. Here an example for a POPC–sphingomyelin–cholesterol (1:1:1) mixture. This composition is a well-established model for mammalian plasma membranes, capturing the compositional balance between unsaturated phosphatidylcholine, saturated sphingolipids, and sterols that drives lateral heterogeneity and lipid raft formation.

.. code-block:: ipython3

   !shape --dio=inp,. -i POPC1-CHOL1-PSM1.pdb -o config -x .pdb --shape="bilayer" -r 'POPC,CHL1,PSM' --nside 10 --origin cog  --frc [0.33,0.33,0.33] > shape.log
   !ls -rt *log

.. code-block:: text

   config_POPE-POPG_frc75x25_bilayer_ns10_zs0A.pdb.log
   config_POPC-CHL1-PSM_frc33x33x33_bilayer_ns10_zs0A.pdb.log

A ternary mixture has now been generated.

.. image:: images/mix.png
   :alt: POPC-CHOL-SM molecule

We are now going to build a more accurate model of the eukaryotic plasma membrane. In this example, we will see how to build an asymmetric bilayer (with different composition between the top and bottom leaflet), as well as how to use an input PDB file which contains multiple lipids some of which will not be used for the top or bottom leaflet.

The plasma membrane of eukaryotic cells exhibits pronounced lipid asymmetry between its outer and inner leaflets, which plays a critical role in regulating membrane structure, dynamics, and function. The outer leaflet is enriched in phosphatidylcholine (PC), sphingomyelin (SM), and cholesterol (Chol), forming tightly packed and often more ordered domains. In contrast, the inner leaflet contains primarily phosphatidylethanolamine (PE) and anionic phospholipids such as phosphatidylglycerol (PG) or phosphatidylserine (PS), which contribute to the negatively charged environment that influences cytosolic protein binding and membrane curvature.

An asymmetric bilayer composed of POPC:SM:Chol (1:1:1) in the outer leaflet and POPE:POPG:Chol (4:1:1) in the inner leaflet provides a biophysically grounded mimic of the mammalian plasma membrane. This composition captures the essential features of lipid asymmetry, electrostatic contrast, and cholesterol-mediated coupling between leaflets, allowing molecular simulations to explore phenomena such as lipid domain formation, leaflet coupling, protein anchoring, and asymmetric membrane mechanics.

Such models are particularly valuable for studying how peptides, peripheral proteins, or small molecules interact differently with the two membrane leaflets, as well as for understanding the effects of asymmetry on membrane curvature, fluidity, and permeability.

Let us have a look at the PDB file containing the 5 required lipid types:

.. code-block:: ipython3

   #!cat inp/POPC1-PSM1-CHOL1-POPE1-POPG1.pdb 
   !echo "$(grep -v HEADER inp/POPC1-PSM1-CHOL1-POPE1-POPG1.pdb | grep -c -E 'POPC|PSM|CHOL|POPE|POPG') atoms in total"
   !echo --
   !head -n 6 inp/POPC1-PSM1-CHOL1-POPE1-POPG1.pdb
   !grep -B 4 -m 5 PSM inp/POPC1-PSM1-CHOL1-POPE1-POPG1.pdb | grep -v HEADER 
   !grep -B 4 -m 5 CHL inp/POPC1-PSM1-CHOL1-POPE1-POPG1.pdb | grep -v HEADER
   !grep -B 4 -m 5 POPE inp/POPC1-PSM1-CHOL1-POPE1-POPG1.pdb | grep -v HEADER
   !grep -B 4 -m 5 POPG inp/POPC1-PSM1-CHOL1-POPE1-POPG1.pdb | grep -v HEADER
   !echo --
   !grep POPG inp/POPE1-POPG1.pdb | tail -n 4

.. code-block:: text

   513 atoms in total
   --
   HEADER    POPC PSM CHL1 POPE POPG template molecule coordinates
   REMARK
   ATOM      1  N   POPC    1      -1.628  -1.762  11.597  1.00  0.00      A    N
   ATOM      2  C12 POPC    1      -2.376  -3.129  11.317  1.00  0.00      A    C
   ATOM      3 H12A POPC    1      -2.294  -3.725  12.214  1.00  0.00      A    H
   ATOM      4 H12B POPC    1      -1.904  -3.650  10.498  1.00  0.00      A    H
   --
   ATOM    131 C316 POPC    1      -3.480  -0.027 -13.887  1.00  0.00      A    C
   ATOM    132 H16X POPC    1      -4.277  -0.802 -13.882  1.00  0.00      A    H
   ATOM    133 H16Y POPC    1      -2.605  -0.568 -14.306  1.00  0.00      A    H
   ATOM    134 H16Z POPC    1      -3.860   0.816 -14.503  1.00  0.00      A    H
   ATOM      1  N   PSM     2      -1.376   0.342  22.342  1.00  0.00      MEMB
   ATOM      2  C15 PSM     2      -0.595   1.059  21.311  1.00  0.00      MEMB
   ATOM      3 H15A PSM     2       0.431   0.722  21.259  1.00  0.00      MEMB
   ATOM      4 H15B PSM     2      -1.083   0.796  20.385  1.00  0.00      MEMB
   --
   ATOM    124 C16F PSM     2       0.038   0.841   1.789  1.00  0.00      MEMB
   ATOM    125 H16F PSM     2      -1.073   0.832   1.752  1.00  0.00      MEMB
   ATOM    126 H16G PSM     2       0.400   1.705   1.191  1.00  0.00      MEMB
   ATOM    127 H16H PSM     2       0.316  -0.094   1.257  1.00  0.00      MEMB
   ATOM      1  C3  CHL1    3      -3.775  -7.397  17.379  1.00  0.00      MEMB
   ATOM      2  H3  CHL1    3      -3.517  -6.331  17.202  1.00  0.00      MEMB
   ATOM      3  O3  CHL1    3      -4.401  -7.489  18.621  1.00  0.00      MEMB
   ATOM      4  H3' CHL1    3      -3.672  -7.240  19.194  1.00  0.00      MEMB
   --
   ATOM     71  C27 CHL1    3       0.116  -8.228   2.302  1.00  0.00      MEMB
   ATOM     72 H27A CHL1    3      -0.473  -7.288   2.245  1.00  0.00      MEMB
   ATOM     73 H27B CHL1    3       1.168  -7.945   2.084  1.00  0.00      MEMB
   ATOM     74 H27C CHL1    3      -0.246  -8.833   1.443  1.00  0.00      MEMB
   ATOM      1  N   POPEX   4      57.909 -54.403 -20.611  1.00  0.00      MEMB  
   ATOM      2  HN1 POPEX   4      58.461 -53.616 -20.213  1.00  0.00      MEMB  
   ATOM      3  HN2 POPEX   4      58.508 -54.759 -21.383  1.00  0.00      MEMB  
   ATOM      4  HN3 POPEX   4      56.908 -54.166 -20.767  1.00  0.00      MEMB  
   --
   ATOM    122 C316 POPEX   4      57.357 -51.356   0.652  1.00  0.00      MEMB  
   ATOM    123 H16X POPEX   4      57.012 -50.685   1.467  1.00  0.00      MEMB  
   ATOM    124 H16Y POPEX   4      56.599 -52.167   0.640  1.00  0.00      MEMB  
   ATOM    125 H16Z POPEX   4      57.515 -50.791  -0.292  1.00  0.00      MEMB  
   ATOM      1  C13 POPGX   5     -56.587 -55.832 -21.434  1.00  0.00      MEMB  
   ATOM      2 H13A POPGX   5     -56.602 -54.772 -21.765  1.00  0.00      MEMB  
   ATOM      3 H13B POPGX   5     -56.845 -56.352 -22.381  1.00  0.00      MEMB  
   ATOM      4  OC3 POPGX   5     -57.600 -56.084 -20.490  1.00  0.00      MEMB  
   --
   ATOM    124 C316 POPGX   2     -56.328 -54.425   3.165  1.00  0.00      MEMB  
   ATOM    125 H16X POPGX   2     -56.351 -54.037   4.206  1.00  0.00      MEMB  
   ATOM    126 H16Y POPGX   2     -56.132 -53.630   2.413  1.00  0.00      MEMB  
   ATOM    127 H16Z POPGX   2     -55.556 -55.219   3.075  1.00  0.00      MEMB  

This file contains, in order:

- POPC (residue 1)

- PSM (sphingomyelin) (residue 2)

- CHL1 (cholesterol) (residue 3)

- POPE (residue 4)

- POPG (residue 5)

In our "shape" command, we will have to list all of them in order, both in the list coming after the "-r" flag, and in the fraction list. Where a component does not appear, the corresponding value in the fraction list at the index (residue-1) will just be 0.0. Also, we can create different compositions between top and bottom leaflet by defining the fraction list as a list of 2 lists, one for the top and one for the bottom leaflet. The command will therefore be

.. code-block:: ipython3

   !shape --dio=inp,. -i POPC1-PSM1-CHOL1-POPE1-POPG1.pdb -o config -x .pdb --shape="bilayer" -r POPC,PSM,CHL1,POPE,POPG  --frc [[0.33,0.33,0.33,0.0,0.0][0.0,0.0,0.17,0.66,0.17]] > shape.log
   !ls -rt *log

.. code-block:: text

   config_POPE-POPG_frc75x25_bilayer_ns10_zs0A.pdb.log
   config_POPC-CHL1-PSM_frc33x33x33_bilayer_ns10_zs0A.pdb.log
   config_POPC-PSM-CHL1-POPE-POPG_frc33x33x33x0x0-0x0x17x66x17_bilayer_ns10_zs0A.pdb.log

The file ``config_POPC-PSM-CHL1-POPE-POPG_frc33x33x33x0x0-0x0x17x66x17_bilayer_ns10_zsep0A.pdb`` has been now created with the different components between top and bottom leaflet:

.. image:: images/asymm.jpg
   :alt: asymmetric molecule

Monolayer with 3:1 POPC:POPG composition
----------------------------------------

A POPC:POPG (3:1) monolayer represents a biologically relevant interfacial model mimicking key features of pulmonary surfactant films and bacterial membrane leaflets, balancing zwitterionic (POPC) and anionic (POPG) lipid components. In the context of pulmonary surfactants, such monolayers reproduce the balance between fluidity and surface activity required to reduce alveolar surface tension during respiration, where PC lipids (especially POPC) dominate the mixture, and PG contributes to interfacial stability and interactions with surfactant proteins. From a bacterial membrane perspective, the POPC:POPG mixture captures the charge asymmetry and packing characteristics of Gram-negative inner membranes, where anionic PG lipids modulate interactions with cationic antimicrobial peptides and divalent cations.

The ``shape`` command is very similar to the one for the 3:1 POPE:POPG bilayer above, with the shape flag obviously indicated as a monolayer, and the addition of the ``zsep`` parameter:

.. code-block:: ipython3

   !shape --dio=inp,. -i POPC1-POPG1.pdb -o config -x .pdb --shape="monolayer" -r 'POPC,POPG' --nside 10 --origin cog  --frc [0.75,0.25] --zsep 2 > shape.log
   !ls -rt *log

.. code-block:: text

   config_POPE-POPG_frc75x25_bilayer_ns10_zs0A.pdb.log
   config_POPC-CHL1-PSM_frc33x33x33_bilayer_ns10_zs0A.pdb.log
   config_POPC-PSM-CHL1-POPE-POPG_frc33x33x33x0x0-0x0x17x66x17_bilayer_ns10_zs0A.pdb.log
   config_POPC-POPG_frc75x25_monolayer_ns10_zs20A.pdb.log

The file ``config_POPC-POPG_frc75x25_monolayer_ns10_zsep20A.pdb`` has been now created and we can have a look at it in NGL Viewer:

.. code-block:: ipython3

   view = nv.show_structure_file('config_POPC-POPG_frc75x25_monolayer_ns10_zs20A.pdb', gui=True)
   # view.gui_style = "NGL"
   view.control.spin([0, 0.7071, 0.7071], np.pi)
   view

.. code-block:: text

   NGLWidget()

As you can see, 2 copies of the same monolayer have been created, with a setup similar to other modelling programs such as CHARMM-GUI. The duplication will help improve sampling of analysed data. Therefore, for monolayers, the ``zsep`` parameter indicates exactly the thickness of the water layer separating the two monolayers (in this case: 2 nm (20 A)).

Again, for setting up a full system and simulation, one can follow the POPC bilayer tutorial.
