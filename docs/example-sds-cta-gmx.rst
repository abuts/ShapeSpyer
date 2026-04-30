.. _GMX_SDS-CTAB_Mix:

.. sectionauthor:: 
  Andrey Brukhno

**GMX: SDS-CTAB mixed micelles**
================================

**Author: Andrey Brukhno**

First, change to ``shapespyer/examples/GMX_SDS-CTAB_Mix``. 
If starting from ``shapespyer/examples``:

.. code-block:: text

  $ cd examples/GMX_SDS-CTAB_Mix
  $ ls inp
  config_smiles_SDS-C10TAB.gro  smiles_SDS-CTA10.sml


1. Generating a 'rod' with random molecule distribution
-------------------------------------------------------

In this example the user could merely use the previously created 3D configurations for 
the two template molecules: SDS and C(10)TAB. We suggest to combine the ones generated from 
SMILES strings, e.g. ``config_smiles_SO4C12.gro`` and ``config_smiles_NC13H30.gro`` from 
the previous examples. The combined ``.gro`` file is found in subdirectory ``inp``:

.. code-block:: text

  $ ls inp/config_smiles*gro
  config_smiles_SDS-C10TAB.gro

.. note::
  We deliberately chose the configurations that are ordered in accordance with the convention
  of indices starting from the central atom in the molecules' hydrophilic head group.

Using this file as input we can generate a mixed molecular assembly with a specified composition:

.. code-block:: text

  $ shape --dio=inp,out -i config_smiles_SDS-C10TAB.gro -o configS -x .gro --stype='rod' -r 'SDS,CTA' --frc=[50,50] -l 15 -t 8

where the option ``--frc=[50,50]`` sets the average fractions of the two compounds in the resulting 
structure, i.e. 50/50 in this case.

Let us see the outputs of the above command:

.. code-block:: text

  $ ls out/configS*rod*

  out/configS_SDS-CTA_frc50x50_rod_nmr178_lr15_cr11.94A_nt8.gro
  out/configS_SDS-CTA_frc50x50_rod_nmr178_lr15_cr11.94A_nt8.gro.log
  out/configS_SDS-CTA_frc50x50_rod_nmr178_lr15_cr11.94A_nt8.gro.inp.yaml
  out/configS_SDS-CTA_frc50x50_rod_nmr178_lr15_cr11.94A_nt8.gro.yaml

Four output files are produced by `shape` tool:
- ``.gro`` - the generated structure in GROMACS format
- ``.log`` - the log file with details of the generation process
- ``.inp.yaml`` - the YAML file with the input parameters used for the generation
- ``.yaml`` - the YAML file with the possibly modified (upon validation) input parameters.
  
We can check the actual numbers of SDS and C10TAB molecules by looking into the log file:

.. code-block:: text

  $ grep number out/configS_SDS-CTA_frc50x50_rod_nmr178_lr15_cr11.94A_nt8.gro.log

  Estimated molecule number in the rod (caps & cylinder) of Rmin = 1.193662 : 178 = 58 + 120
  Check estimated and actual molecule numbers: 178 =?= 178
  Total number of molecules = 178

  $ grep dist out/configS_SDS-CTA_frc50x50_rod_nmr178_lr15_cr11.94A_nt8.gro.log

  Molecule distribution = [89, 89]

We see that the overall number of molecules in the generated 'rod' is 178, which equals 
the estimated molecule number. The total molecule number is the sum of the numbers in 
the two hemispheres (caps) and the cylindrical portion of the rod, which is 58 + 120 = 178.

The actual distribution of the two compounds is 89/89, which is exactly the requested 50/50 %.
That is, the created 'rod' consists of 89 SDS and 89 CTA molecules. 

Check the generated 'rod' structure in VMD.

a) Along the Z axiz:

.. image:: images/SDS-CTAB10-rodS-N15-t8-T178-88x90-z0.png
  :width: 300
  :alt: CTAB ring configuration viewed along Z axiz

b) In the XY plane (from above):

.. image:: images/SDS-CTAB10-rodS-N15-t8-T178-88x90-xy.png
  :width: 300
  :alt: CTAB ring configuration - XY in plane view

Let's reduce its inner cavity by allowing for smaller minimum distance between the terminal C-atoms,
i.e. using the option ``--dmin=0.4``.

.. code-block:: text

  $ shape --dio=inp,out -i config_smiles_SDS-C10TAB.gro -o configS -x .gro --stype='rod' -r 'SDS,CTA' --frc=[50,50] -l 15 -t 8 --dmin=0.4

  $ grep number out/configS_SDS-CTA_frc50x50_rod_nmr178_lr15_cr9.55A_dm4A_nt8.gro.log

  Estimated molecule number in the rod (caps & cylinder) of Rmin = 0.95493 : 178 = 58 + 120
  Check estimated and actual molecule numbers: 178 =?= 178
  Total number of molecules = 178

  $ grep "Molecule distribution" out/configS_SDS-CTA_frc50x50_rod_nmr178_lr15_cr9.55A_dm4A_nt8.gro.log

  Molecule distribution = [89, 89]

The final compact 'rod' structure is illustrated below. Note that, while the molecules' placement 
changed to smaller circles, their molecule numbers and distribution remained the same in this case.

a) Along the Z axiz:

.. image:: images/SDS-CTAB10-rodS-N15-t8-T168-83x85-z0.png
  :width: 300
  :alt: CTAB ring configuration viewed along Z axiz

b) In the XY plane (from above):

.. image:: images/SDS-CTAB10-rodS-N15-t8-T168-83x85-xy.png
  :width: 300
  :alt: CTAB ring configuration - XY in plane view


2. Replicating the rod and placing the replicas on a lattice
------------------------------------------------------------

The following four lattice types are currently supported, wherelattice type 
is specified by the option ``--stype`` of tool ``shape``:

- ``lcub`` for simple cubic lattice (one node per unit cell), 
- ``lbcc`` for body-centred cubic lattice (two nodes per unit cell), 
- ``lfcc`` for face-centred cubic lattice (four nodes per unit cell), and
- ``lhcp`` for hexagonal close-packed lattice (eight nodes per unit cell). 

.. note::
  Note that the **unit cell dimensions** are determined by the **bounding box dimensions** of 
  the input structure **plus the solvation buffer** (filling the gap between the replicas), 
  which is set by the option ``--sbuf`` (the default value is 1.0 nm). This applies to 
  the simple cubic lattice, whereas the unit cell dimensions of the other lattices are derived 
  from the simple cubic cell by rescaling so that the nearest-neighbour distance between 
  the nodes is preserved (so that the solvation buffer size is maintained).

The unit cells of the supported lattices are illustrated below (populated by an SDS-CTAB rod-micelles):

a) Simple Cubic (**lcub**):

.. image:: images/configL_SDS-CTA_lcub_nl-1x1x1_VMD-3DS.png
  :width: 500
  :alt: Simple cubic unit cell with SDS-CTAB rod assembly

b) Body-Centred Cubic (**lbcc**):

.. image:: images/configL_SDS-CTA_lbcc_nl-1x1x1_VMD-3DS.png
  :width: 500
  :alt: Body-centred cubic unit cell with 2 SDS-CTAB rods assemblies

c) Face-Centred Cubic (**lfcc**):

.. image:: images/configL_SDS-CTA_lfcc_nl-1x1x1_VMD-3DS.png
  :width: 500
  :alt: Face-centred cubic unit cell with 4 SDS-CTAB rods assemblies

d) Hexagonal Close-Packed (**lhcp**):

.. image:: images/configL_SDS-CTA_lhcp_nl-1x1x1_VMD-3DS.png
  :width: 500
  :alt: Hexagonal close-packed unit cell with 8 SDS-CTAB rods assemblies


The number of **unit cell replicas** along each axis is set by the option ``--nl`` of tool ``shape``. 
If a single value is provided, it will be used for all three dimensions. The user can also 
specify different numbers of unit cells along each axis separately, e.g. ``--nl=[2,3,4]``.

To place replicas of the rod assembly on a simple cubic lattice with 2 unit cells replicated 
in each dimension, use the following command:

.. code-block:: text
 
  $ shape --dio=out,out -i configS_SDS-CTA_frc50x50_rod_nmr178_lr15_cr9.55A_dm4A_nt8.gro -o configL -x .gro --stype='lcub' -r 'SDS,CTA' --nl 2

Check the new structure in VMD:

a) In XY plane (along OZ axis):

.. image:: images/configL_SDS-CTA_lcub_nl-2x2x2_VMD-XY_CPK-gapsS.png
  :width: 500
  :alt: mixed SDS-CTAB rods configuration on a cubic lattice - XY in-plane view

b) In XZ plane (along OY axis):

.. image:: images/configL_SDS-CTA_lcub_nl-2x2x2_VMD-ZXS.png
  :width: 500
  :alt: mixed SDS-CTAB rods configuration on a cubic lattice - XZ in-plane view

a) In XZ plane with PBC images:

.. image:: images/configL_SDS-CTA_lcub_nl-2x2x2_VMD-ZX_PBCS.png
  :width: 500
  :alt: mixed SDS-CTAB rods configuration on a cubic lattice - XZ-in plane view PBC images

We can also tilt the rods at arbitrary polar angles (alpha and theta) before placing them on the lattice:
By the next command the rods are first rotated by ``alpha = 30`` degrees (in the XY plane) and 
``theta = 60`` degrees (in the XZ plane) and then placed on the nodes of the simple cubic lattice:

.. code-block:: text
 
  $ shape --dio=out,out -i configS_SDS-CTA_frc50x50_rod_nmr178_lr15_cr9.55A_dm4A_nt8.gro -o configL -x .gro --stype='lcub' -r 'SDS,CTA' --nl 2 --alpha=30 --theta=60

Check the new structure in VMD:

a) Arbitrary 3D angle view:

.. image:: images/configL_SDS-CTA_lcub_nl-2x2x2_azml30_altu60_VMD-3DS.png
  :width: 500
  :alt: mixed SDS-CTAB rods configuration on a cubic lattice - XZ in plane view

To familiarize themselves with the tool and the above mentioned options, the users are advised to 
try generating other lattices with rods (or any other shape) placed on lattice nodes on their own.


3. Extracting replicas on a lattice within a radial cutoff
----------------------------------------------------------

During the generation of a particular lattice populated with an input structure, the ``shape`` tool 
can also be instructed to extract aggregate replicas on the lattice nodes within a certain cutout radius 
from the "central" node placed at the origin. 

This is done by combining two options: ``--offset`` and ``--rcut``. 
The former sets the **absolute position of the "central" node** upon extraction, 
whereas the latter sets the **cutout radius in cell units(!)**.

.. note::
  As long as ``--offset`` option is used, the "central" node will be placed at the specified absolute 
  position in space, irrespective of the cell and simulation box dimensions(!). 
  
  The use of this option in combination with ``--rcut`` allows for extracting the nodes within 
  the cutoff distance followed by placement of the input aggregates on these nodes only. 
  
  Finally, specifying two cutoff radii, e.g. ``--rcut=[0.75, 1.25]``, will extract only the nodes 
  found within a spherical slice between radii of ``0.75`` and ``1.25`` **in cell units**.

Below we illustrate the above with a few examples of lattice cutouts in the case of spherical 
SDS micelles, which are better suited for visualization purposes. 

Extracting spherical cutouts of a simple cubic lattice
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Cutout of the simple cubic lattice with the "central" node at the origin and cutoff radius of 1.5 cell units:

.. code-block:: text

  $ shape --dio=inp,out -i configS_SDS_mi41_ball_nmr80_lr16_dm4A.gro -o configL -x .gro --stype='lcub' -r 'SDS' --nl 3 --offset=[0,0,0] --rcut=1.5

.. image:: images/configL_SDS_lcub_nl-3x3x3_rc1.5CU_offs-x0y0z0A_VMD_3DS.png
  :width: 500
  :alt: SDS micelles on a cubic lattice within a cutoff radius of 1.5 cell units

As above, but with a cutoff radius of 1.25 cell units:

.. code-block:: text

  $ shape --dio=inp,out -i configS_SDS_mi41_ball_nmr80_lr16_dm4A.gro -o configL -x .gro --stype='lcub' -r 'SDS' --nl 3 --offset=[0,0,0] --rcut=1.25

.. image:: images/configL_SDS_lcub_nl-3x3x3_rc1.25CU_offs-x0y0z0A_VMD_3DS.png
  :width: 500
  :alt: SDS micelles on a cubic lattice within a cutoff radius of 1.25 cell units

.. note::
  If one uses ``--rcut=[0.75,1.25]``, the central node will be excluded from the cutout.

As above, but with option ``--nl= 3,3,2``, excluding the top Z-layer of nodes:

.. code-block:: text

  $ shape --dio=inp,out -i configS_SDS_mi41_ball_nmr80_lr16_dm4A.gro -o configL -x .gro --stype='lcub' -r 'SDS' --nl=[3,3,2] --offset=[0,0,0] --rcut=1.25

.. image:: images/configL_SDS_lcub_nl-3x3x2_rc1.25CU_offs-x0y0z0A_VMD_3DS.png
  :width: 500
  :alt: SDS micelles on a cubic lattice within a cutoff radius of 1.25 cell units


Extracting spherical cutouts of body-centered cubic lattice
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

By running similar commands for BCC lattice, we get the following structures.

With options ``--stype='lbcc' --nl 3 --offset=[0,0,0] --rcut=1.5``:

.. image:: images/configL_SDS_lbcc_nl-3x3x3_rc1.5CU_offs-x0y0z0A_VMD_XY-3DS.png
  :width: 500
  :alt: SDS micelles on a BCC lattice within a cutoff radius of 1.5 cell units

With options ``--stype='lbcc' --nl 3 --offset=[0,0,0] --rcut=1.25``:

.. image:: images/configL_SDS_lbcc_nl-3x3x3_rc1.25CU_offs-x0y0z0A_VMD_3DS.png
  :width: 500
  :alt: SDS micelles on a BCC lattice within a cutoff radius of 1.25 cell units

Another view of the same structure:

.. image:: images/configL_SDS_lbcc_nl-3x3x3_rc1.25CU_offs-x0y0z0A_VMD_3D2S.png
  :width: 500
  :alt: SDS micelles on a BCC lattice within a cutoff radius of 1.25 cell units

With options ``--stype='lbcc' --nl 3 --offset=[0,0,0] --rcut=[0.75,1.25]``:

.. image:: images/configL_SDS_lbcc_nl-3x3x3_rc0.75-1.25CU_offs-x0y0z0A_VMD_3DS.png
  :width: 500
  :alt: SDS micelles on a BCC lattice within a cutoff radius of 1.25 cell units


Extracting spherical cutouts of face-centered cubic lattice
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

By running similar commands for FCC lattice, we get the following structures.

With options ``--stype='lfcc' --nl 3 --offset=[0,0,0] --rcut=1.25``:

.. image:: images/configL_SDS_lfcc_nl-3x3x3_rc1.25CU_offs-x0y0z0A_VMD_XY-3DS.png
  :width: 500
  :alt: SDS micelles on a FCC lattice within a cutoff radius of 1.25 cell units

Another view of the same structure:

.. image:: images/configL_SDS_lfcc_nl-3x3x3_rc1.25CU_offs-x0y0z0A_VMD_XYZ-3DS.png
  :width: 500
  :alt: SDS micelles on a FCC lattice within a cutoff radius of 1.25 cell units

With options ``--stype='lfcc' --nl 3 --offset=[0,0,0] --rcut=0.99``:

.. image:: images/configL_SDS_lfcc_nl-3x3x3_rc0.99CU_offs-x0y0z0A_VMD_XY-3DS.png
  :width: 500
  :alt: SDS micelles on a FCC lattice within a cutoff radius of 0.99 cell units

Another view of the same structure:

.. image:: images/configL_SDS_lfcc_nl-3x3x3_rc0.99CU_offs-x0y0z0A_VMD_YZX-3DS.png
  :width: 500
  :alt: SDS micelles on a FCC lattice within a cutoff radius of 0.99 cell units

Yet another view of the same structure:

.. image:: images/configL_SDS_lfcc_nl-3x3x3_rc0.99CU_offs-x0y0z0A_VMD_XYZ2-3DS.png
  :width: 500
  :alt: SDS micelles on a FCC lattice within a cutoff radius of 0.99 cell units


Extracting spherical cutouts of hexagonal-closed-packed lattice
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With options ``--stype='lhcp' --nl 2 --offset=[0,0,0] --rcut=1.25``:

.. image:: images/configL_SDS_lhcp_nl-3x3x3_rc1.25CU_offs-x0y0z0A_VMD_XY-3DS.png
  :width: 500
  :alt: SDS micelles on a HCP lattice within a cutoff radius of 1.25 cell units

Another view of the same structure:

.. image:: images/configL_SDS_lhcp_nl-3x3x3_rc1.25CU_offs-x0y0z0A_VMD_XYZ-3DS.png
  :width: 500
  :alt: SDS micelles on a HCP lattice within a cutoff radius of 1.25 cell units

Yet another view of the same structure:

.. image:: images/configL_SDS_lhcp_nl-3x3x3_rc1.25CU_offs-x0y0z0A_VMD_XZ-3DS.png
  :width: 500
  :alt: SDS micelles on a HCP lattice within a cutoff radius of 1.25 cell units

With options ``--stype='lhcp' --nl 2,2,1 --offset=[0,0,0] --rcut=1.25``:

.. image:: images/configL_SDS_lhcp_nl-2x2x1_rc1.25CU_offs-x0y0z0A_VMD_XZ-3DS.png
  :width: 500
  :alt: SDS micelles on a HCP lattice within a cutoff radius of 1.25 cell units


.. note::
  Note the stricking similarities between the cutouts of the FCC and HCP lattices, 
  which is due to the fact that both lattices are **hexagonally-close-packed** and 
  differ only in the stacking sequence (and orientation with respect to the axes) 
  of their hexagonal layers: **AB-AB** along the Z-axis for HCP, and **ABC-ABC** 
  along the XYZ-mid axis for FCC.

  Note also how the BCC lattice can also be viewed as a **planar hexagonal** arrangement 
  repeated along the XYZ-mid axis without any shift or rotation, i.e. pure **AA** stacking.

.. note::
  The above examples of lattice cutouts are provided for illustrative purposes only. 
  The users are encouraged to try different combinations of the above options to 
  achieve the results suited for their purposes.

To illustrate a practical application of the lattice cutouts, below we show an example 
of a plausible multicomponent LNP containing inverted lipid vesicles in FCC arrangement.

.. image:: images/shell-lfcc13_LNP_combi_Zcut-LW_650x650.png
   :alt: Blebs_LNP_combi

Yet another example is a plausible multicomponent 'bleb' LNP structure, 
where one of the blebs contains lipid vesicles in FCC arrangement, 
whereas the other one can be loaded with some cargo like a drug or mRNA.

.. image:: images/blebs2-lfcc10_LNP_combi_Ycut-LW_800x610.png
   :alt: Blebs_LNP_combi

...

