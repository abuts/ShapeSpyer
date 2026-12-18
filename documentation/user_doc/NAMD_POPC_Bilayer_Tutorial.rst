NAMD workflow for POPC bilayer
==============================

**NOTE:** Before attempting to follow this tutorial, please make sure that the necessary packages are installed in their environment: ``numpy``, ``matplotlib``, ``nglview``, ``ipywidgets``. The Shapespyer installation instructions can be found here: `https://simnavi.gitlab.io/shapespyer.io/installation.html <https://simnavi.gitlab.io/shapespyer.io/installation.html>`__

POPC is a zwitterionic phospholipid used commonly as the main component of a mammalian bilayer membrane.

.. image:: images/POPC.png
   :alt: POPC molecule

In this tutorial, we will generate a POPC bilayer with Shapespyer. We will then:

1. Create the first topology file (in .psf format, as read by NAMD) based on the CHARMM36 force field

2. Solvate the structure and add ions

3. Create the topology of the final structure

4. Generate input files for minimisation, equilibration and production runs

5. Run the simulations!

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

.. code-block:: ipython3

   # list the contents of the 'inp' dir
   # !ls
   !ls inp

.. code-block:: text

   equil_template.conf  POPC.pdb		 singlewat.pdb
   min_template.conf    prod_template.conf

A sample coordinate file is provided (in PDB format). This can be used as input for shape script to generate a 3D configuration of the POPC bilayer.

One can check the contents of POPC.pdb:

.. code-block:: ipython3

   #!cat inp/POPC.pdb
   !head inp/POPC.pdb

.. code-block:: text

   HEADER    POPC single molecule coordinates
   REMARK
   ATOM      1  N   POPCA   1      -1.628  -1.762  11.597  1.00  0.00      A    N
   ATOM      2  C12 POPCA   1      -2.376  -3.129  11.317  1.00  0.00      A    C
   ATOM      3 H12A POPCA   1      -2.294  -3.725  12.214  1.00  0.00      A    H
   ATOM      4 H12B POPCA   1      -1.904  -3.650  10.498  1.00  0.00      A    H
   ATOM      5  C13 POPCA   1      -0.222  -2.018  11.969  1.00  0.00      A    C
   ATOM      6 H13A POPCA   1      -0.225  -2.752  12.761  1.00  0.00      A    H
   ATOM      7 H13B POPCA   1       0.347  -2.478  11.174  1.00  0.00      A    H
   ATOM      8 H13C POPCA   1       0.321  -1.190  12.400  1.00  0.00      A    H

NOTE: User is advised to check both initial (input) and final (output) molecular structures (.gro, .xyz, .pdb) visually with the aid of graphical visualisation tools such as NGL Viewer (`https://github.com/nglviewer/nglview <https://github.com/nglviewer/nglview>`__), or VMD (`https://www.ks.uiuc.edu/Research/vmd/ <https://www.ks.uiuc.edu/Research/vmd/>`__).

Here we use NGL Viewer to visualise POPC.pdb. Alternatively, one could view the molecule in VMD.

.. code-block:: ipython3

   view = nv.show_structure_file('inp/POPC.pdb')
   view

.. code-block:: text

   NGLWidget()

0. Generating a bilayer with shape
==================================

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

We will use the following options:

- **dio** : The option specifies two directories (folders) where to (i) find input configuration files and (o) store output configuration files; in this case, it will look for input and output in the same directory

- **-i** : provides the name of the input file with the template coordinates of a single POPC molecule;

- **-o** : base-name of the output file that will contain the coordinates of all the generated molecules placed in the requested (bilayer) configuration;

- **-x** : extension (format) of the output file

- **-s** stands for the shape specification, which takes bilayer as an argument in this case;

- **-r** stands for the residue name(s) to be found and matched in the input configuration file (POPC in this case);

- **--nside** : number of POPC molecules to be repeated on each side of the membrane

- **--origin cog** : the center of geometry of the bilayer will be placed at the origin (0, 0, 0).

The last possible option (we will not use it here, as it assumes a prior knowledge of the system) is **zsep**, which is the distance (nm) along the Z axis between the head (``mext``) atoms in the two leaflets of the bilayer. If not specified, it is defined as twice the distance between the "head" (``mext``) and the "tail" (``mint``) atoms on the POPC lipid molecule, plus the default **dmin** (0.5 nm) to avoid atom clashes.

We use therefore the following command:

.. code-block:: ipython3

   !shape --dio=inp,. -i POPC.pdb -o config -x .pdb --shape="bilayer" -r 'POPC' --nside 10 --origin cog > shape.log
   ! ls -rt conf*

.. code-block:: text

   config_POPC_bilayer_ns10_zs0A.pdb.inp.yaml
   config_POPC_bilayer_ns10_zs0A.pdb.yaml
   config_POPC_bilayer_ns10_zs0A.pdb.log
   config_POPC_bilayer_ns10_zs0A.pdb

**NOTE:** The command given above will output information about the progress made by the script into a log file with the same base name as the main output (i.e. **.pdb** configuration file) appended by extension **.log**.

Let us visualise the generated bilayer structure (``config_POPC_bilayer_ns10_zsep0A.pdb``) in NGL Viewer:

.. code-block:: ipython3

   view = nv.show_structure_file('config_POPC_bilayer_ns10_zs0A.pdb', gui=True)
   # view.gui_style = "NGL"
   view.control.spin([0, 0.7071, 0.7071], np.pi)
   view

.. code-block:: text

   NGLWidget()

**NOTE:** With the parameter ``gui=True`` in the ``view`` API as the second argument for ``nv.show_structure_file()`` call, the default (demo) **IPyWidgets GUI** should pop up, providing the user with handy controls to manipulate the visualisation properties. If this does not work on your system, uncomment the next line by removing the hash symbol ``#``, in which case the native **NGL GUI** will be loaded.

1. Creating the first topology for the generated structure
==========================================================

Let's look at the relevant options in the relevant script namd-write-psf.py by running its help feature:

.. code-block:: ipython3

   !namd-setup-psf --help

.. code-block:: text

   The script creates NAMD .psf file based on input .pdb file.

   Usage:
       namd-setup-psf
       namd-setup-psf (-h | --help)
       namd-setup-psf [-i <input>] [-o <output>] 
       namd-setup-psf [--inp <input>] [--out <output>] 

   Options:
       -h --help                Show help page.
       -i --inp <input>         Input PDB file for the system (3D coordinates etc)
       -o --out <output>        Output topology PSF file

The script will use a) the PDB file of the bilayer and b) the general atom type and bond description in the CHARMM generalised force field files contained in the ``toppar`` directory, to build a topology ``psf`` file which will include information about mass and partial charges of the single atoms, bonds, angles, dihedrals and impropers for the whole structure.  The script needs an input file (if not specified, it will be taken from the YAML file generated by shape) to be specified with the flag **-in**, and the name of an output file with ".psf" extension. In this case, we are using the PDB generated by ``shape``, so we can run the script through the following command.

.. code-block:: ipython3

   !namd-setup-psf --inp config_POPC_bilayer_ns10_zs0A.pdb --out config_POPC_bilayer_ns10_zs0A.psf

.. code-block:: text

   function parse_pdb() took: 0.04367 seconds
   function parse_rtf() took: 0.04288 seconds
   function write_psf() took: 0.71267 seconds
   function main() took: 0.80628 seconds

2. Solvating the bilayer and adding ions
========================================

To prepare the bilayer for the simulation, the system must be solvated first, i.e. water has to be added to the top and the bottom leaflet. Then, if the system is charged (the topology files contains all the partial charges, so it will be worked out from there), counterions will need to be added. Finally, an extra ionic strength is commonly added. The ``solvate.py`` scripts performs all of these functions. Let's look at the relevant options in ``solvate.py`` by running its help feature:

.. code-block:: ipython3

   !namd-solvate --help

.. code-block:: text

   This script adds water and ions to the bilayer built by shape. The user can choose whether to not add
   any ions, just neutralise the system or add a specific ionic strength in mM. The ion type can also
   be chosen.

   Usage:
       namd-solvate
       namd-solvate (-h | --help) 
       namd-solvate [--inp <pdb_file,topology>] [--layer_type <layer_type>] [--out <outfile>] [--zlayer <float>] [--cation <cation>] [--anion <anion>] [--saltconc <saltconc>]

   Options:
       -h --help     Show this screen.
       --inp <pdb_file,topology>   Input pdb and its topology file, separated by a comma
       --layer_type <layer_type>   Layer type ('bilayer' or 'monolayer')
       --out <outfile>             Ionized pdb [default: ionized.pdb]
       --zlayer <float>            Thickness of the z layer [default: 20.0]
       --cation <cation>           Species of salt cations - options: LI, NA, MG, K, CA, RU, CS, BA, ZN, CD. [default: NA]
       --anion <anion>             Species of salt anions  [default: CL]
       --saltconc <saltconc>       Set concentration of salt in solution to <saltconc>
                                   mM/L (if set to 0.0 and system charge greater or lower than 0, neutralise) [default: 0.0]

The name of the input ``pdb`` and ``psf`` will have to be indicated manually with the option **--inp**. Optionally, we can indicate:

- the name the pdb file of the solvated system with the option **--out**;

- the thickness (in Angstroms) of the water layer along the z axis (**--zlayer**)

- the cation type (**--cation**)

- the anion type (**--anion**)

- the final salt concentration we want (if 0, neutralisation if needed will be performed anyway) (**--saltconc**)

Let's try for example to add water with a layer of 15 Angstroms and a salt concentration 0.15 mM:

.. code-block:: ipython3

   !namd-solvate --inp config_POPC_bilayer_ns10_zs0A.pdb,config_POPC_bilayer_ns10_zs0A.psf  --out POPC-TIP3P-NA-CL_bilayer.pdb --zlayer 20 --saltconc 0.15 --layer_type bilayer

.. code-block:: text

   function replace_water_with_ions() took: 0.17591 seconds
   function main() took: 1.64553 seconds

The file ``POPC-TIP3P-NA-CL_bilayer.pdb`` has been now created. Let's look at what has been added to the initial bilayer file:

.. code-block:: ipython3

   !tail -n 20 POPC-TIP3P-NA-CL_bilayer.pdb

.. code-block:: text

   ATOM  41273  OH2 TIP3 4839       9.413 -20.839 -43.799  0.00  0.00      W   
   ATOM  41274   H1 TIP3 4839      10.231 -20.446 -43.987  0.00  0.00      W   
   ATOM  41275   H2 TIP3 4839       9.683 -21.781 -43.724  0.00  0.00      W   
   ATOM  41276  OH2 TIP3 4840      20.375  15.664 -46.120  0.00  0.00      W   
   ATOM  41277   H1 TIP3 4840      21.193  16.057 -46.308  0.00  0.00      W   
   ATOM  41278   H2 TIP3 4840      20.645  14.722 -46.045  0.00  0.00      W   
   ATOM  41279  SOD SOD     1      -7.488   7.502  44.032  1.00  0.00      NA
   ATOM  41280  SOD SOD     2     -20.432  16.616 -38.036  1.00  0.00      NA
   ATOM  41281  SOD SOD     3       6.151 -20.317 -35.791  1.00  0.00      NA
   ATOM  41282  SOD SOD     4     -19.615   4.054  47.589  1.00  0.00      NA
   ATOM  41283  SOD SOD     5      17.699  15.875  48.854  1.00  0.00      NA
   ATOM  41284  SOD SOD     6     -24.830  26.011  42.628  1.00  0.00      NA
   ATOM  41285  SOD SOD     7     -22.920 -21.373  37.373  1.00  0.00      NA
   ATOM  41286  CLA CLA     1       1.602   6.961  44.784  1.00  0.00      CL
   ATOM  41287  CLA CLA     2     -10.924  17.885 -43.261  1.00  0.00      CL
   ATOM  41288  CLA CLA     3      15.919  18.377  39.086  1.00  0.00      CL
   ATOM  41289  CLA CLA     4     -31.433  12.082 -43.553  1.00  0.00      CL
   ATOM  41290  CLA CLA     5      10.981  18.100 -49.538  1.00  0.00      CL
   ATOM  41291  CLA CLA     6      -9.786  16.392 -41.370  1.00  0.00      CL
   ATOM  41292  CLA CLA     7      29.499   1.756  40.218  1.00  0.00      CL

**NOTE:** ATOM records for water molecules (TIP3), 6 Na+ atoms (SOD) and 6 Cl- atoms (CLA) have been appended to the original PDB file. We can now visualise the system.

.. code-block:: ipython3

   view = nv.show_structure_file('POPC-TIP3P-NA-CL_bilayer.pdb', gui=True)
   # view.gui_style = "NGL"
   view.control.spin([0, 0.7071, 0.7071], np.pi)
   view

.. code-block:: text

   NGLWidget()

3. Creating the topology for the solvated/ionized system
========================================================

This is needed to run the simulation. We are going to run again namd-write-psf.py. This time we need to indicate our input file, as it's not generated through ``shape``.

.. code-block:: ipython3

   !namd-setup-psf --in POPC-TIP3P-NA-CL_bilayer.pdb --out POPC-TIP3P-NA-CL_bilayer.psf

.. code-block:: text

   function parse_pdb() took: 0.06302 seconds
   function parse_rtf() took: 0.04316 seconds
   function write_psf() took: 0.82797 seconds
   function main() took: 0.94230 seconds

We are now ready to start the simulation. This will involve 3 steps:

- energy minimisation

- equilibration, with the lipid heads kept in place by a harmonic constraint, so to equilibrate the hydrophobic lipid tails

- production run

We will need to write 3 NAMD input files for these steps. Templates are provided, and we can use these as a starting point and generate our own with a choice of parameters. Let's look at them:

.. code-block:: ipython3

   !ls inp

.. code-block:: text

   equil_template.conf  POPC.pdb		 singlewat.pdb
   min_template.conf    prod_template.conf

``min_template.conf``, ``equil_template.conf`` and ``prod_template.conf`` are the 3 template files to be used. The first one, ``min_template.conf``, will require also two more parameters/inputs:

- the initial dimension of the system and its center, to provide a "cell" for the simulation

- a file which is equivalent to ``ionized.pdb`` but contains the information about the atoms to be constrained.

These two will be calculated automatically upon creation of the custom minimisation file. The help function of the script ``namd-write-files.py`` suggests us the custom parameters we can use to modify the templates:

.. code-block:: ipython3

   !namd-setup-equil --help

.. code-block:: text

   This script prepares the NAMD input files for minimisation, equilibration and production,
   allowing the choice of file names, temperature and number of MD steps for each phase.

   Usage:
       namd-setup-equil 
       namd-setup-equil (-h | --help)
       namd-setup-equil [--out_min <outfile1>] [--out_equil <outfile2>] [--out_prod <outfile3>]  [--struct <structure>] [--temp <temperature>] [--steps_min <steps1>] [--steps_equil <steps2>] [--steps_prod <steps3>] 

   Options:
       -h --help                Show this screen.
       --out_min <outfile1>     Custom input file for minimisation [default: min.conf]
       --out_equil <outfile2>   Custom input file for equilibration [default: equil.conf]
       --out_prod <outfile3>    Custom input file for production [default: prod_1.conf]
       --struct <structure>     Input structure (root) [default: ionized]    
       --temp <temperature>     Temperature for simulation (Kelvin) [default: 300]
       --steps_min <steps1>     Minimization steps  [default: 10000]
       --steps_equil <steps2>   Equilibration steps [default: 1000000]
       --steps_prod <steps3>    Production steps    [default: 10000000]

- **out_min**, **out_equil** and **out_prod** are the names for the 3 NAMD input files we need.

- **struct** is the base-name of our inputs (we should have a ``.pdb`` and a ``.psf`` file with this root in our working directory).

- **temp** is the temperature we want to perform the simulation at

- **steps_min**, **steps_equil** and **steps_prod** are the number of simulation steps (default timestep: 1fs) we want for the 3 stages.

Let's run the script with a low number of steps for each stage in order to speed up the tutorial (in real life, longer minimisations/equilibrations/productions are needed!).

.. code-block:: ipython3

   !namd-setup-equil  --struct POPC-TIP3P-NA-CL_bilayer --out_min POPC-TIP3P-NA-CL_bilayer_min.conf --out_equil POPC-TIP3P-NA-CL_bilayer_equil.conf --out_prod POPC-TIP3P-NA-CL_bilayer_prod.conf --temp 300 --steps_min 100 --steps_equil 1000 --steps_prod 1000

Have a look at the files that have been created:

.. code-block:: ipython3

   !ls -nrt

.. code-block:: text

   total 26752
   -rw-rw-r-- 1 1000 1000 1579924 Dec  3 19:15 NAMD_POPC_Bilayer_Tutorial0.html
   drwxrwxr-x 2 1000 1000    4096 Dec  3 19:15 runs
   drwxrwxr-x 2 1000 1000    4096 Dec  3 19:15 toppar
   drwxrwxr-x 2 1000 1000    4096 Dec  5 11:30 ND_SLD
   -rw-rw-r-- 1 1000 1000  473096 Dec 10 17:57 NAMD_POPC_Bilayer_TutorialN.html
   -rw-rw-r-- 1 1000 1000  473096 Dec 18 19:11 NAMD_POPC_Bilayer_Tutorial.html
   drwxrwxr-x 2 1000 1000    4096 Dec 18 19:13 _images
   drwxrwxr-x 2 1000 1000    4096 Dec 18 19:18 ref-out
   drwxrwxr-x 2 1000 1000    4096 Dec 18 19:18 inp
   -rw-rw-r-- 1 1000 1000  156645 Dec 18 19:30 NAMD_POPC_Bilayer_Tutorial.ipynb
   -rw-rw-r-- 1 1000 1000     594 Dec 18 19:31 config_POPC_bilayer_ns10_zs0A.pdb.inp.yaml
   -rw-rw-r-- 1 1000 1000     602 Dec 18 19:31 config_POPC_bilayer_ns10_zs0A.pdb.yaml
   -rw-rw-r-- 1 1000 1000    4685 Dec 18 19:31 config_POPC_bilayer_ns10_zs0A.pdb.log
   -rw-rw-r-- 1 1000 1000 1474114 Dec 18 19:31 config_POPC_bilayer_ns10_zs0A.pdb
   -rw-rw-r-- 1 1000 1000 7820167 Dec 18 19:31 config_POPC_bilayer_ns10_zs0A.psf
   -rw-rw-r-- 1 1000 1000 3179614 Dec 18 19:31 POPC-TIP3P-NA-CL_bilayer.pdb
   -rw-rw-r-- 1 1000 1000 8984420 Dec 18 19:31 POPC-TIP3P-NA-CL_bilayer.psf
   -rw-rw-r-- 1 1000 1000 3179614 Dec 18 19:31 POPC-TIP3P-NA-CL_bilayer.fix
   -rw-rw-r-- 1 1000 1000    1700 Dec 18 19:31 POPC-TIP3P-NA-CL_bilayer_min.conf
   -rw-rw-r-- 1 1000 1000    1743 Dec 18 19:31 POPC-TIP3P-NA-CL_bilayer_equil.conf
   -rw-rw-r-- 1 1000 1000    1550 Dec 18 19:31 POPC-TIP3P-NA-CL_bilayer_prod.conf

``POPC-TIP3P-NA-CL_bilayer_min.conf``, ``POPC-TIP3P-NA-CL_bilayer_equil.conf`` and ``POPC-TIP3P-NA-CL_bilayer_prod.conf`` are the NAMD inputs that have been created with our custom parameters. ``POPC-TIP3P-NA-CL_bilayer.fix`` is instead the equivalent of ``POPC-TIP3P-NA-CL_bilayer.pdb`` where we have constrained the phosphate atoms with a force constant of 1 kcal/mol:

.. code-block:: ipython3

   !head -22 POPC-TIP3P-NA-CL_bilayer.fix

.. code-block:: text

   HEADER    PDB coords for molecule set POPC  0.00  0.00      M   
   CRYST1   51.000   51.000   70.395  91.00  91.00  91.00 P 1           1  1.00  1.00      M   
   ATOM      1    N POPC    1     -23.750 -23.750  28.110  0.00  0.00      M   
   ATOM      2  C12 POPC    1     -24.479 -25.135  27.870  0.00  0.00      M   
   ATOM      3 H12A POPC    1     -24.464 -25.668  28.809  0.00  0.00      M   
   ATOM      4 H12B POPC    1     -23.950 -25.709  27.124  0.00  0.00      M   
   ATOM      5  C13 POPC    1     -22.375 -23.977  28.599  0.00  0.00      M   
   ATOM      6 H13A POPC    1     -22.437 -24.655  29.437  0.00  0.00      M   
   ATOM      7 H13B POPC    1     -21.751 -24.488  27.880  0.00  0.00      M   
   ATOM      8 H13C POPC    1     -21.863 -23.120  29.011  0.00  0.00      M   
   ATOM      9  C14 POPC    1     -23.647 -22.860  26.877  0.00  0.00      M   
   ATOM     10 H14A POPC    1     -24.647 -22.924  26.477  0.00  0.00      M   
   ATOM     11 H14B POPC    1     -23.411 -21.824  27.071  0.00  0.00      M   
   ATOM     12 H14C POPC    1     -22.894 -23.221  26.192  0.00  0.00      M   
   ATOM     13  C15 POPC    1     -24.451 -23.040  29.270  0.00  0.00      M   
   ATOM     14 H15A POPC    1     -24.060 -22.047  29.438  0.00  0.00      M   
   ATOM     15 H15B POPC    1     -24.366 -23.587  30.198  0.00  0.00      M   
   ATOM     16 H15C POPC    1     -25.499 -22.898  29.049  0.00  0.00      M   
   ATOM     17  C11 POPC    1     -25.963 -24.879  27.429  0.00  0.00      M   
   ATOM     18 H11A POPC    1     -26.378 -24.450  28.367  0.00  0.00      M   
   ATOM     19 H11B POPC    1     -26.445 -25.858  27.225  0.00  0.00      M   
   ATOM     20    P POPC    1     -27.285 -23.915  25.423  1.00  1.00      M   

The P atom (last line) has the third to last column set to 1.00 instead of 0.00, this will tell NAMD where to apply the positional restraint.

Let's have a look at the relevant sections of ``min.conf``:

.. code-block:: ipython3

   !cat POPC-TIP3P-NA-CL_bilayer_min.conf

.. code-block:: text

   structure             POPC-TIP3P-NA-CL_bilayer.psf
   coordinates           POPC-TIP3P-NA-CL_bilayer.pdb
   outputName              POPC-TIP3P-NA-CL_bilayer_min

   set temperature       300

   firsttimestep         0

   paraTypeCharmm	      on
   parameters            toppar/par_all36_lipid.prm
   parameters            toppar/par_all36_prot.prm
   parameters            toppar/par_all27_prot_na.prm

   temperature           $temperature

   cellBasisVector1      66.5  0.    0.
   cellBasisVector2      0.    56.5  0.
   cellBasisVector3      0.    0.    100.6
   cellOrigin            0.42 -0.25 -0.08

   wrapWater             on
   wrapAll               on
   wrapNearest           on

   exclude               scaled1-4
   1-4scaling            1.0
   cutoff                14.
   switching             on
   switchdist            10.
   pairlistdist          15

   timestep              1.0  
   rigidBonds            none  
   nonbondedFreq         1
   fullElectFrequency    2  
   stepspercycle         20

   PME                   yes
   PMEGridSpacing 1.0

   langevin              on    
   langevinDamping       1     
   langevinTemp          $temperature

   useGroupPressure      yes 
   useFlexibleCell       yes  
   useConstantArea       no  

   langevinPiston        on
   langevinPistonTarget  1.01325 ;#  in bar -> 1 atm
   langevinPistonPeriod  200.
   langevinPistonDecay   50.
   langevinPistonTemp    $temperature

   restartfreq           1000     
   dcdfreq               1000
   xstFreq               1000
   outputEnergies        1000
   outputPressure        1000

   constraints           on
   consexp               2
   consref               POPC-TIP3P-NA-CL_bilayer.pdb
   conskfile             POPC-TIP3P-NA-CL_bilayer.fix
   conskcol              B
   margin                3

   minimize              100

``cellBasisVector1``, ``cellBasisVector2``, ``cellBasisVector3`` and ``cellOrigin`` have been automatically calculated and inserted based on the size of the system. ``ionized.fix`` is used in the ``constraints`` section.

Let's have a look at the differences between ``POPC-TIP3P-NA-CL_bilayer_min.conf`` and ``POPC-TIP3P-NA-CL_bilayer_equil.conf``:

.. code-block:: ipython3

   !diff POPC-TIP3P-NA-CL_bilayer_min.conf POPC-TIP3P-NA-CL_bilayer_equil.conf

.. code-block:: text

   5c5
   < outputName              POPC-TIP3P-NA-CL_bilayer_min
   ---
   > outputName             POPC-TIP3P-NA-CL_bilayer_equil
   8a9,13
   > set inputname             POPC-TIP3P-NA-CL_bilayer_min
   > bincoordinates             POPC-TIP3P-NA-CL_bilayer_min.coor
   > binvelocities             POPC-TIP3P-NA-CL_bilayer_min.vel
   > extendedSystem             POPC-TIP3P-NA-CL_bilayer_min.xsc
   > 
   16,22d20
   < temperature           $temperature
   <  
   < cellBasisVector1      66.5  0.    0.
   < cellBasisVector2      0.    56.5  0.
   < cellBasisVector3      0.    0.    100.6
   < cellOrigin            0.42 -0.25 -0.08
   < 
   65c63
   < consexp               2
   ---
   > consexp               1
   69c67
   < margin                3
   ---
   > margin                20
   71c69
   < minimize              100
   ---
   > run              1000

``outputName`` is changed; in ``POPC-TIP3P-NA-CL_bilayer_equil.conf``, an "input" section has appeared with ``inputname``, ``bincoordinates``, ``binvelocities`` and ``extendedSystem`` taking coordinates, velocities and box size from the previous run, so the cell parameters disappear. The exponent for the force constant of the restraints is lower, and we have ``run`` as command in place of ``minimize``.

Let's look now at the differences between ``POPC-TIP3P-NA-CL_bilayer_equil.conf`` and ``POPC-TIP3P-NA-CL_bilayer_prod.conf``:

.. code-block:: ipython3

   !diff POPC-TIP3P-NA-CL_bilayer_equil.conf POPC-TIP3P-NA-CL_bilayer_prod.conf

.. code-block:: text

   5c5
   < outputName             POPC-TIP3P-NA-CL_bilayer_equil
   ---
   > outputName             POPC-TIP3P-NA-CL_bilayer_prod
   9,12c9,12
   < set inputname             POPC-TIP3P-NA-CL_bilayer_min
   < bincoordinates             POPC-TIP3P-NA-CL_bilayer_min.coor
   < binvelocities             POPC-TIP3P-NA-CL_bilayer_min.vel
   < extendedSystem             POPC-TIP3P-NA-CL_bilayer_min.xsc
   ---
   > set inputname             POPC-TIP3P-NA-CL_bilayer_equil
   > bincoordinates             POPC-TIP3P-NA-CL_bilayer_equil.coor
   > binvelocities             POPC-TIP3P-NA-CL_bilayer_equil.vel
   > extendedSystem             POPC-TIP3P-NA-CL_bilayer_equil.xsc
   62,67d61
   < constraints           on
   < consexp               1
   < consref               POPC-TIP3P-NA-CL_bilayer.pdb
   < conskfile             POPC-TIP3P-NA-CL_bilayer.fix
   < conskcol              B
   < margin                20

Inputs and outputs obviously change, but the important thing is that the constraints section disappears in ``POPC-TIP3P-NA-CL_bilayer_prod.conf``, so we have now a fully unbiased production run.

We would now run the 3 stages with ``namd2 POPC-TIP3P-NA-CL_bilayer_min.conf``, then ``namd2 POPC-TIP3P-NA-CL_bilayer_equil.conf``, finally ``namd2 POPC-TIP3P-NA-CL_bilayer_prod.conf``. Here, to save time, the results are provided in the **runs** directory:

.. code-block:: ipython3

   !ls -nrt runs

.. code-block:: text

   total 87428
   -rw-rw-r-- 1 1000 1000  3243370 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer.pdb
   -rw-rw-r-- 1 1000 1000  8926810 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer.psf
   -rwxrwxr-x 1 1000 1000     1540 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_equil.conf
   -rw-rw-r-- 1 1000 1000   918916 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_equil.coor
   -rw-rw-r-- 1 1000 1000    87598 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_equil.out
   -rw-rw-r-- 1 1000 1000  8088596 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_equil.dcd
   -rwxrwxr-x 1 1000 1000     1608 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_min.conf
   -rw-rw-r-- 1 1000 1000     2399 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_equil.xst
   -rw-rw-r-- 1 1000 1000      273 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_equil.xsc
   -rw-rw-r-- 1 1000 1000   918916 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_equil.vel
   -rw-rw-r-- 1 1000 1000  1010884 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_min.coor
   -rw-rw-r-- 1 1000 1000  5055476 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_min.dcd
   -rw-rw-r-- 1 1000 1000  6208537 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_min.out
   -rwxrwxr-x 1 1000 1000     1406 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_prod.conf
   -rw-rw-r-- 1 1000 1000      805 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_min.xst
   -rw-rw-r-- 1 1000 1000      198 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_min.xsc
   -rw-rw-r-- 1 1000 1000  1010884 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_min.vel
   -rw-rw-r-- 1 1000 1000  1010884 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_prod.coor
   -rw-rw-r-- 1 1000 1000 50552276 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_prod.dcd
   -rw-rw-r-- 1 1000 1000  1287010 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_prod.out
   -rw-rw-r-- 1 1000 1000  1010884 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_prod.vel
   -rw-rw-r-- 1 1000 1000      274 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_prod.xsc
   -rw-rw-r-- 1 1000 1000   139030 Dec  3 19:15 POPC-NA-CL-TIP3_bilayer_prod.xst

**POPC-NA-CL-TIP3_bilayer_min.dcd** is the trajectory of the minimisation, visible with VMD. **POPC-NA-CL-TIP3_bilayer_min.xsc**, **POPC-NA-CL-TIP3_bilayer_min.coor** and **POPC-NA-CL-TIP3_bilayer_min.vel** are the restart files used by ``POPC-NA-CL-TIP3_bilayer_equil.conf``. **POPC-NA-CL-TIP3_bilayer_equil.dcd** will be the trajectory of the equilibration, visible with VMD. **POPC-NA-CL-TIP3_bilayer_equil.xsc**, **POPC-NA-CL-TIP3_bilayer_equil.coor** and **POPC-NA-CL-TIP3_bilayer_equil.vel** are the restart files used by ``POPC-NA-CL-TIP3_bilayer_prod.conf``.

We can now use ``POPC-NA-CL-TIP3_bilayer_prod.dcd`` for all our analyses. For example, we can use the script ``namd-bilayer-calculate-ndens-sld`` to calculate the number densities of each atom of the system as averaged across the trajectory and the scattering length density per element (after separating water contributions), so that they could be used in conjuction with experiment for structure determination. Let's see how the script works:

.. code-block:: ipython3

   !namd-bilayer-calculate-ndens-sld --help

.. code-block:: text

   The script calculates the number densities and scattering length densities (SLD) for every atom found in the input
   topology file (.psf), by averaging over the input trajectory file (.dcd).

   Usage:
     namd-bilayer-calculate-ndens-sld -r <ref_file> -d <dcd_file> [-t <top_file>] [-b <z_bin_size>] [-s <file>] [-o <DIR>] [--sld]
     namd-bilayer-calculate-ndens-sld (-h | --help)

   Options:
     -h --help                Show this help page
     -r <ref_file>            Reference configuration file (.gro/.pdb)
     -d <dcd_file>            Input trajectory file (.dcd)
     -t <top_file>            Input topology file (.psf)
     -b <z_bin_size>          The bin size along OZ axis (Angstrom)
     -s <evolution.dat>       Save evolution for the cell to a file (cell_evolution.dat)
     -o DIR --outdir DIR      Output directory for NDENS & SLD files [default: ND_SLD].
     --sld                    Calculate scattering length densities. 

We need:

- a reference file (**-r**) in PDB or GRO format, which can be the initial structure before simulation;

- a trajectory file (**-d**) in .DCD format

- a topology file (**-t**) in .PSF or .ITP format

- (optionally) a bin size for the calculation along z (**-b**), default 0.5 Angstrom.

.. code-block:: ipython3

   !namd-bilayer-calculate-ndens-sld -r runs/POPC-NA-CL-TIP3_bilayer.pdb -d runs/POPC-NA-CL-TIP3_bilayer_prod.dcd -t runs/POPC-NA-CL-TIP3_bilayer.psf -b 0.5 --sld > namd-bilayer-calculate-ndens-sld.log

Let's have a look at the files that have been produced in the output directory (default = 'ND_SLD').

.. code-block:: ipython3

   !ls -nrt ND_SLD

.. code-block:: text

   total 620
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 N_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C12_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H13A_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H12B_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H12A_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C13_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H13C_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H13B_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C14_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H14A_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H14C_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H14B_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C15_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H15C_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H15B_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H15A_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C11_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 P_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H11B_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H11A_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 O14_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 O13_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 O12_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 O11_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 HB_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 HA_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C1_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 O21_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 HS_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C2_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 O22_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C22_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C21_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 HX_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H2S_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H2R_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C3_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 O31_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 HY_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C31_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 O32_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H2Y_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H2X_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C32_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H3S_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H3R_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C23_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H4S_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H4R_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C25_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C24_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H6R_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H5S_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H5R_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C26_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H7R_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H6S_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C27_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H8S_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H8R_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H7S_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C28_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H91_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H101_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C29_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C210_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H11S_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H11R_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C211_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H12S_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H12R_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C213_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C212_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H14R_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H13S_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H13R_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C214_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H15R_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H14S_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C215_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H16S_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H16R_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H15S_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C216_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H17S_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H17R_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C218_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C217_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H18T_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H18S_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H18R_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C33_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H3Y_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H3X_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C34_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H5X_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H4Y_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H4X_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C35_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H6Y_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H6X_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H5Y_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C36_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H7Y_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H7X_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C37_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H8Y_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H8X_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C39_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C38_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H9Y_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H9X_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H10X_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C310_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H11Y_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H11X_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H10Y_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C311_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H12Y_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H12X_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C312_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H13Y_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H13X_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C314_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C313_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H14Y_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H14X_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C315_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H16X_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H15Y_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H15X_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 C316_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 OH2_TIP3.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H1_TIP3.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H16Z_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H16Y_POPC.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 SOD_SOD.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 H2_TIP3.dat
   -rw-rw-r-- 1 1000 1000 3908 Dec 18 19:32 CLA_CLA.dat
   -rw-rw-r-- 1 1000 1000 4244 Dec 18 19:32 SLD_N.dat
   -rw-rw-r-- 1 1000 1000 4412 Dec 18 19:32 SLD_H.dat
   -rw-rw-r-- 1 1000 1000 4244 Dec 18 19:32 SLD_C.dat
   -rw-rw-r-- 1 1000 1000 4244 Dec 18 19:32 SLD_P.dat
   -rw-rw-r-- 1 1000 1000 4244 Dec 18 19:32 SLD_O.dat
   -rw-rw-r-- 1 1000 1000 4244 Dec 18 19:32 SLD_S.dat
   -rw-rw-r-- 1 1000 1000 4244 Dec 18 19:32 SLD_O_water.dat
   -rw-rw-r-- 1 1000 1000 4412 Dec 18 19:32 SLD_H_water.dat

Let's have a look for example at the average number density for the headgroup phosphate of the membrane:

.. code-block:: ipython3

   filename = 'ND_SLD/P_POPC.dat'
   # Load the data
   data = np.loadtxt(filename)
   z = data[:, 0]
   density = data[:, 1]
   # Plot
   plt.figure(figsize=(6, 4))
   plt.plot(z, density, label='Number Density')
   plt.xlabel('Position (z) [A]')
   plt.ylabel('Number Density [1/A³]')
   plt.title('Number Density Profile')
   plt.grid(True)
   plt.legend()
   plt.tight_layout()

   # Save or show
   plt.show()

.. image:: images/NAMD_POPC_Bilayer_Tutorial_output_01.png
   :alt: No description has been provided for this image

.. code-block:: ipython3

   filename = 'ND_SLD/SLD_P.dat'
   # Load the data
   data = np.loadtxt(filename)
   z = data[:, 0]
   density = data[:, 1]
   # Plot
   plt.figure(figsize=(6, 4))
   plt.plot(z, density, label='Scattering Length Density')
   plt.xlabel('Position (z) [A]')
   plt.ylabel('SLD [1/A^2]')
   plt.title('Scattering Length Density Profile')
   plt.grid(True)
   plt.legend()
   plt.tight_layout()

   # Save or show
   plt.show()

.. image:: images/NAMD_POPC_Bilayer_Tutorial_output_02.png
   :alt: No description has been provided for this image
