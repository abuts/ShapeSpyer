DPD Workflow for SDS - SodiumDodecylSulphate micelle
====================================================

If necessary, follow the Shapespyer installation instructions: `https://simnavi.gitlab.io/shapespyer.io/installation.html <https://simnavi.gitlab.io/shapespyer.io/installation.html>`__

SDS has a positively charged headgroup (SO\ :math:`_{4}^{-}`) and a hydrophobic tail of 12 hydrocarbon groups, i.e. it is an anionic 'surfactant' (*surface active agent*). SDS is commonly used as a detergent and emulsifier in cleaning products, personal care products, and in protein electrophoresis.

.. image:: images/SDS_VMD_CPK_SOminus.png
   :alt: SDS molecule

The directory (``shapespyer/examples/DPD_SDS_Ball``) contains exemplar inputs and outputs for a DPD workflow in the case of pure SDS systems using a coarse-grained (CG) representation of SDS molecules. The basis for this CG representation follows `this article <https://pubs.acs.org/doi/full/10.1021/acs.jctc.8b00075>`__, generally putting two 'heavy atoms' or water molecules into a 'bead' (CG particle) with the following types available to us.

.. list-table::
   :header-rows: 1

   * - Bead name
     - Descriptive name
     - Contents of bead
   * - H2O
     - Water
     - 2 H\ :math:`_2`\ O molecules
   * - CH2CH2
     - Alkyl group
     - CH\ :math:`_2`\ CH\ :math:`_2` molecular fragment
   * - CH3
     - Terminal alkyl group
     - CH\ :math:`_3` molecular fragment
   * - SO3OCH2
     - Sulphate group
     - SO\ :math:`_3`\ OCH\ :math:`_2` molecular fragment (net charge of :math:`-1`)
   * - NA
     - Hydrated sodium ion (ion-water complex)
     - Na ion + 2 H\ :math:`_2`\ O molecules (net charge of :math:`+1`)

Using these bead types, our SDS molecule consists of a SO3OCH2 bead, five CH2CH2 beads and one (smaller) CH3 bead: by applying this coarse-graining scheme to the above atomistic representation, it looks like this.

.. image:: images/SDS_VMD_CG.png
   :alt: SDS CG molecule

The objective of this notebook is to train users to perform the following tasks:

1. Arrange CG molecules in a planar 'ring' (disc) configuration

2. Generate a spherical micelle, or a monolayer 'ball' structure

3. Generate a spherical vesicle, or a multilayer 'ball' structure

4. Generate a cylindrical stack, or a monolayer 'rod' topped with hemispherical caps

5. Prepare and run equilibration and 'production run' DPD simulations, along with post-simulation analyses, for a micelle

Directory structure
-------------------

``inp`` contains the required input files:

``inp/FIELD_*`` - FIELD files with required force-fields and topologies for DL_MESO_DPD calculations, and 3D coordinates for template CG molecules (e.g. FIELD_SDS_DPD)

``ref-out`` - contains sample (reference) output files (DL_MESO_DPD CONFIG files) generated based on inputs in ``inp``

``ref-equil`` - reference files for an equilibration run to compare with

``ref-prod`` - reference files for a production run to compare with

NOTE: The user is strongly advised to be careful not to overwrite the files in ``inp`` and ``ref*`` directories, but instead create their own:

``usr-*`` - directories where users can store their outputs and execute short equilibration/production runs

Prerequisites and necessary imports:
------------------------------------

Before attempting to follow this tutorial, the user should make sure that the necessary packages are installed in their environment: ``numpy``, ``matplotlib``, ``tqdm``, ``nglview``, ``mdtraj``, ``ipywidgets``.

The user also needs to make sure that the ``usr-out`` subdirectory is present - if not, create it: ``mkdir usr-out``.

.. code-block:: ipython3

   import os
   # visualisation
   import nglview as nv
   import mdtraj as md
   from nglview import NGLWidget
   # math and plotting tools
   import numpy as np
   import matplotlib.pyplot as plt
   # layout control
   from ipywidgets import Layout, Box

   box_layout = Layout(display='flex',
                       flex_flow='column',
                       width='100%') #save the box_layout for all visualisations

Before proceeding any further, ensure that the current directory path ends with ``shapespyer/examples/SDS-DPD``:

.. code-block:: ipython3

   !pwd
   !echo
   # uncomment the following command if `pwd` finishes with `examples`
   # comment out the following command if `pwd` finishes with `SDS-DPD`
   #%cd ./SDS-DPD
   #
   # need to add 'shapespyer/scripts' to the user's PATH variable (do it only once!)
   !echo $PATH
   #!export PATH=/home/user/shapespyer/scripts:$PATH
   #!echo $PATH
   # list the contents of inp
   !echo
   !ls inp

Two DL_MESO_DPD FIELD files are provided, which each contain a prototype configuration for our coarse-grained SDS molecule, bond connectivity and interaction data: one configuration (FIELD_SDS_DPD) has come from the results of a previous DPD calculation, while the other (FIELD_SDS_DPD_SMILES) was found by finding the centres-of-masses for each bead from an atomic structure of SDS generated using a SMILES string. The molecule prototypes are normally required to enable DL_MESO_DPD to construct its own randomised configurations, but ``shape`` can use them to generate 3D configurations of the SDS molecules in *idealised* chemical geometries (see below).

One can check the contents of, say, ``inp/FIELD_SDS_DPD`` (change the file name on the command below to see the contents of the other files):

.. code-block:: ipython3

   !cat inp/FIELD_SDS_DPD

**NOTE:** The user is advised to check both initial (input) and final (output) molecular structures (CONFIG files) visually with the aid of graphical visualisation tools such as **NGL Viewer** (`https://github.com/nglviewer/nglview <https://github.com/nglviewer/nglview>`__), or **VMD** (`https://www.ks.uiuc.edu/Research/vmd/ <https://www.ks.uiuc.edu/Research/vmd/>`__).

To make it easier for the user to look at the prototype molecular configurations, we have constructed CHARMM ``.dcd`` files from these prototypes and a ``.psf`` file that works for both configurations to provide information about bond connectivity and bead properties. These files can be loaded by NGL Viewer using the code block below.

.. code-block:: ipython3

   #traj = md.load('inp/config_SDS_DPD.dcd', top='inp/config_SDS_DPD.psf')
   traj = md.load('inp/config_SDS_DPD_SMILES.dcd', top='inp/config_SDS_DPD.psf')
   t = nv.MDTrajTrajectory(traj)
   view = nv.NGLWidget(t)
   view.add_representation('spacefill', selection='.SO3O', color='yellow', radius=0.5*1.234)
   view.add_representation('spacefill', selection='.CH2C', color='cyan', radius=0.5*1.074)
   view.add_representation('spacefill', selection='.CH3', color='cyan', radius=0.5*0.955)
   view

Note we are customising how our beads are displayed in NGL Viewer based on their species names (truncated to four letters by NGL Viewer's PSF file reader), setting their colours and radii accordingly (scaling the latter to make it easier to see how the beads connect together).

When ``shape`` is run, a DL_MESO_DPD CONFIG file will be created. This cannot be opened directly by NGL Viewer, but we have supplied the ``dlm-visualise-dcd`` script to convert it and the FIELD file into ``.dcd`` and ``.psf`` files. The same script can also be used to convert output files with configurations, including restart files (export) and trajectories (HISTORY), from DL_MESO_DPD to the same format. CONFIG files can be opened in VMD, including the ones we have supplied with the prototype molecules, although the user should select 'DL_POLY CONFIG' as the file format.

1. Generating a ring
--------------------

A **ring** is the simplest molecular arrangement that the ``shape`` script can generate. Rings also serve as the main *'building blocks'* when creating other assemblies, such as spheres, cylinders and vesicles. Therefore, it is important for us to master shaping up rings to perfection.

The following command will take file ``inp/FIELD_SDS_DPD`` as input, create a molecular ring structure and store the output file with the coordinates in the subdirectory ``usr-out``.

.. code-block:: ipython3

   !mkdir usr-out
   !shape --dio=inp,usr-out -i FIELD_SDS_DPD -o config1 -x .dlm -s ring -r SDS -l 15 --ldpd=0.564622

where we used the following options:

**--dio** option specifies two directories (folders) where to (i) find input configuration files and (o) store output configuration files;

**-i** provides the name of the input file with the template coordinates of an SDS molecule (chosen to be one of the DL_MESO_DPD FIELD files);

**-o** and **-x** define the base-name and extension of the output file that will contain the coordinates of all the generated molecules placed in the requested (ring) configuration;

**-s** stands for the shape specification, which takes **ring** as an argument in this case;

**-r** stands for the residue name(s) or molecule type to be found and matched in the input configuration file (**SDS** in this case);

**-l** takes a whole number as an argument, specifying the number of molecules in the ring.

**--ldpd** defines the DPD simulation length scale in nanometres, which depends upon the level of coarse-graining used in our model (in this case, the interaction cutoff distance for water beads with two H\ :math:`_2`\ O molecules each, which equals 0.564622 nm).

**NOTE:** By default, the command given above will throw some information on the screen (as above) -- the output relays the progress made by the script (plus error messages if any), which might clutter the terminal view. However, it is easy to redirect all the output into a *log file* by appending the command with ``&> shape.log`` instruction, in which case both **stdout** and **stderr** outputs will be flushed into ``shape.log`` file.

Let us visualise the generated ring structure (``usr-out/CONFIG_config1_SDS_ring_lr15``) in NGL Viewer by first converting it into DCD and PSF files with the coordinates and topology using our ``dlm-visualise-dcd`` script. Note that we have to set the length and mass scales to match with our coarse-graining basis: the length scale as we did when running ``shape`` (given in nm) and the mass scale (given in unified atomic mass units or Daltons, *almost* equivalent to g mol\ :math:`^{-1}`) is also based on two H\ :math:`_2`\ O molecules per water bead.

.. code-block:: ipython3

   !dlm-visualise-dcd --in usr-out/CONFIG_config1_SDS_ring_lr15 --field inp/FIELD_SDS_DPD --out usr-out/config1_SDS_ring_lr15 --mscale 36.030560 --lscale 0.564622
   traj = md.load('usr-out/config1_SDS_ring_lr15.dcd', top='usr-out/config1_SDS_ring_lr15.psf')
   t = nv.MDTrajTrajectory(traj)
   view = nv.NGLWidget(t, gui=True)
   view.add_representation('spacefill', selection='.SO3O', color='yellow', radius=1.234)
   view.add_representation('spacefill', selection='.CH2C', color='cyan', radius=1.074)
   view.add_representation('spacefill', selection='.CH3', color='cyan', radius=0.955)
   view.control.spin([0, 0, 1], np.pi)
   view

**NOTE:** With the parameter ``gui=True`` in the ``view`` API (added as an additional argument in the ``nv.NGLWidget()`` call), the **NGL Viewer GUI** pops up, providing the user with handy controls to manipulate the visualisation properties!

**NOTE:** If the original molecular configuration is not straight, the resulting structure will bear its '*orientation footprint*'.

There is, however, an option ``--fxz`` that allows us to try and automatically 'flatten' the ring(s) by minimizing the molecules' 'thickness' in the Z dimension:

.. code-block:: ipython3

   !shape --dio=inp,usr-out -i FIELD_SDS_DPD -o config1 -x .dlm --shape='ring' -r 'SDS' -l 15 --fxz --ldpd=0.564622 > usr-out/shape1_SDS_ring_lr15_fxz.log
   !dlm-visualise-dcd --in usr-out/CONFIG_config1_SDS_ring_lr15_fxz --field inp/FIELD_SDS_DPD --out usr-out/config1_SDS_ring_lr15_fxz --mscale 36.030560 --lscale 0.564622
   traj = md.load('usr-out/config1_SDS_ring_lr15_fxz.dcd', top='usr-out/config1_SDS_ring_lr15_fxz.psf')
   t = nv.MDTrajTrajectory(traj)
   view = nv.NGLWidget(t)
   view.add_representation('spacefill', selection='.SO3O', color='yellow', radius=1.234)
   view.add_representation('spacefill', selection='.CH2C', color='cyan', radius=1.074)
   view.add_representation('spacefill', selection='.CH3', color='cyan', radius=0.955)
   view.control.spin([0, 0, 1], np.pi)
   view

**Rotate the view in order to see the effect of flattening!** Note that it might not flatten the molecules perfectly, but instead tries to maximise the distance of the molecule pointing inwards in the ring structure.

Now we will use the configuration given in ``inp/FIELD_SDS_DPD_SMILES``, where the prototype SDS molecule has been created by 'coarse graining' an atomic configuration of SDS generated from a SMILES string. The effective centres-of-masses of the beads have been determined, leading to an almost perfectly linear molecule.

.. code-block:: ipython3

   !shape --dio=inp,usr-out -i FIELD_SDS_DPD_SMILES -o configS -x .dlm --shape='ring' -r 'SDS' -l 15 --ldpd=0.564622 > usr-out/shape_SDS_ring_lr15.log
   !dlm-visualise-dcd --in usr-out/CONFIG_configS_SDS_ring_lr15 --field inp/FIELD_SDS_DPD_SMILES --out usr-out/configS_SDS_ring_lr15 --mscale 36.030560 --lscale 0.564622
   traj = md.load('usr-out/configS_SDS_ring_lr15.dcd', top='usr-out/configS_SDS_ring_lr15.psf')
   t = nv.MDTrajTrajectory(traj)
   view = nv.NGLWidget(t)
   view.add_representation('spacefill', selection='.SO3O', color='yellow', radius=1.234)
   view.add_representation('spacefill', selection='.CH2C', color='cyan', radius=1.074)
   view.add_representation('spacefill', selection='.CH3', color='cyan', radius=0.955)
   view.control.spin([0, 0, 1], np.pi)
   view

**Rotate the view in order to check whether the new ring configuration is flat!**

Since our coarse-grained SDS molecule is a single chain without any branches, ``shape`` can easily work out its '**bone vector**', which is used to work out how the molecules are aligned into the generated structure. This vector is defined between two beads and bridges the 'interior' and 'exterior' circles (more generally, surfaces) in our structure. By convention, the *innermost* ('interior') bead is the last bead in the longest available chain (bead 6, the CH\ :math:`_3` at the end of the alkane chain), while the *most external* ('exterior') bead is the first (bead 0, the SO\ :math:`_3`\ OCH\ :math:`_2` head group).

If the user wants to use a different chain or branch as the 'bone vector', the ``--mint`` and ``--mext`` options can be used to specify the interior and exterior beads in the molecule. Alternatively, the ``--rev`` flag can be used to swap the two 'bone' beads:

.. code-block:: ipython3

   !shape --dio=inp,usr-out -i FIELD_SDS_DPD_SMILES -o configS -x .dlm --shape='ring' -r 'SDS' -l 15 --rev --ldpd=0.564622 > usr-out/shape_SDS_ring_lr15_rev.log
   !dlm-visualise-dcd --in usr-out/CONFIG_configS_SDS_ring_lr15_rev --field inp/FIELD_SDS_DPD_SMILES --out usr-out/configS_SDS_ring_lr15_rev --mscale 36.030560 --lscale 0.564622
   traj = md.load('usr-out/configS_SDS_ring_lr15_rev.dcd', top='usr-out/configS_SDS_ring_lr15_rev.psf')
   t = nv.MDTrajTrajectory(traj)
   view = nv.NGLWidget(t)
   view.add_representation('spacefill', selection='.SO3O', color='yellow', radius=1.234)
   view.add_representation('spacefill', selection='.CH2C', color='cyan', radius=1.074)
   view.add_representation('spacefill', selection='.CH3', color='cyan', radius=0.955)
   view.control.spin([0, 0, 1], np.pi)
   view

2. Generating a ball
--------------------

To generate a spherical micelle, we simply replace the option ``-s ring`` for ``-s ball``.

Since the straightened SDS configuration generated from SMILES allows for placing molecules closer to each (without atom clashes), we can use the ``--dmin`` option to reduce the minimal distance between the 'interior' atoms:

.. code-block:: ipython3

   !shape --dio=inp,usr-out -i FIELD_SDS_DPD_SMILES -o configS -x .dlm -s ball -r SDS -l 16 --dmin=0.4 --ldpd=0.564622 > usr-out/shape_SDS_ball_l16_dm4A.log
   !dlm-visualise-dcd --in usr-out/CONFIG_configS_SDS_ball_nmr80_lr16_dm4A --field inp/FIELD_SDS_DPD_SMILES --out usr-out/configS_SDS_ball_nmr80_lr16_dm4A --mscale 36.030560 --lscale 0.564622
   traj = md.load('usr-out/configS_SDS_ball_nmr80_lr16_dm4A.dcd', top='usr-out/configS_SDS_ball_nmr80_lr16_dm4A.psf')
   t = nv.MDTrajTrajectory(traj)
   view = nv.NGLWidget(t)
   view.add_representation('spacefill', selection='.SO3O', color='yellow', radius=1.234)
   view.add_representation('spacefill', selection='.CH2C', color='cyan', radius=1.074)
   view.add_representation('spacefill', selection='.CH3', color='cyan', radius=0.955)
   view.control.spin([0, 0, 1], np.pi)
   view

**NOTE:** Here ``-l 16`` corresponds to the *number of molecules on the equatorial (largest) ring* in the spherical arrangement. With this option (``-l #``) some trial and error might be necessary to obtain the closest micelle size to the desired one. The number of molecules that were generated can be found in the last line of the log file: 80 in this case, and also note the ``_nmr80_`` suffix in the output file name.

One can, however, use a combination of other options (``--fill=fibo -n #``) for generating a 'ball' comprising a particular (arbitrary) number of molecules:

.. code-block:: ipython3

   !shape --dio=inp,usr-out -i FIELD_SDS_DPD_SMILES -o configS -x .dlm -s ball --fill=fibo -n90 -r SDS --dmin=0.4 --ldpd=0.564622 > usr-out/shape_SDS_ball_n90_dm4A.log
   !dlm-visualise-dcd --in usr-out/CONFIG_configS_SDS_ball_nmf90_dm4A --field inp/FIELD_SDS_DPD_SMILES --out usr-out/configS_SDS_ball_nmf90_dm4A --mscale 36.030560 --lscale 0.564622
   traj = md.load('usr-out/configS_SDS_ball_nmf90_dm4A.dcd', top='usr-out/configS_SDS_ball_nmf90_dm4A.psf')
   t = nv.MDTrajTrajectory(traj)
   view = nv.NGLWidget(t)
   view.add_representation('spacefill', selection='.SO3O', color='yellow', radius=1.234)
   view.add_representation('spacefill', selection='.CH2C', color='cyan', radius=1.074)
   view.add_representation('spacefill', selection='.CH3', color='cyan', radius=0.955)
   view.control.spin([0, 0, 1], np.pi)
   view

The ``_nmf90_`` suffix in the output file name indicates the number of molecules in the generated molecular assembly.

**NOTE:** The options ``--fill=fibo --nmols=#`` employ a different algorithm, a so-called **Fibonacci spiral** on a spherical surface: the molecules are not arranged into circles of different latitudes, but rather follow a spiral arrangement, which you may be able to notice while rotating the structure above.

Generally, the 'Fibonacci spiral' algorithm aims to place points on a sphere as uniformly as possible while maintaining the average (surface) area per point. The drawback of this strategy is that the resulting points are not placed equidistantly and the resulting average density is normally lower than when using latitudal ring placement. The clear advantage, though, is that an arbitrary number of points (molecules) can be fitted onto a unit sphere, which one can then blow up to the desired size.

3. Generating a vesicle
-----------------------

So far we have only generated *monolayer* micelles. We can also generate a *multi-layered ball* with alternating hydrophobic and hydrophilic shells:

.. code-block:: ipython3

   !shape --dio=inp,usr-out -i FIELD_SDS_DPD_SMILES -o configS -x .dlm -s ves -l 16 -r SDS --ldpd=0.564622 > usr-out/shape_SDS_ves_nmr540_lr16.log
   !dlm-visualise-dcd --in usr-out/CONFIG_configS_SDS_ves_nmr638_lr16 --field inp/FIELD_SDS_DPD_SMILES --out usr-out/configS_SDS_ves_nmr638_lr16 --mscale 36.030560 --lscale 0.564622
   traj = md.load('usr-out/configS_SDS_ves_nmr638_lr16.dcd', top='usr-out/configS_SDS_ves_nmr638_lr16.psf')
   t = nv.MDTrajTrajectory(traj)
   view = nv.NGLWidget(t, gui=True)
   view.add_representation('spacefill', selection='.SO3O', color='yellow', radius=1.234)
   view.add_representation('spacefill', selection='.CH2C', color='cyan', radius=1.074)
   view.add_representation('spacefill', selection='.CH3', color='cyan', radius=0.955)
   view

**NOTE:** One can play with ``clip_far`` and ``clip_near`` controls in the **Preference** tab to get a desired cross-sectional view.

**NOTE:** It would make more sense with reverted atom order -- Why?.. Try adding the ``--rev`` option!

4. Generating a rod
-------------------

Next we generate a *rod* structure - a cylindrically shaped micelle with semi-spherical caps. This time we use keyword ``rod`` (instead of ``ring`` or ``ball``) and add the number of *turns* along its length by using an extra option '``-t 10``'. Note that the number of molecules necessary to form the caps is automatically adjusted to fit the arrangement.

.. code-block:: ipython3

   !shape --dio=inp,usr-out -i FIELD_SDS_DPD_SMILES -o configS -x .dlm -s rod -r SDS -l 15 -t 10 --ldpd=0.564622 > usr-out/shape_SDS_rod_l15_nt10.log
   !dlm-visualise-dcd --in usr-out/CONFIG_configS_SDS_rod_nmr208_lr15_nt10 --field inp/FIELD_SDS_DPD_SMILES --out usr-out/configS_SDS_rod_nmr208_lr15_nt10 --mscale 36.030560 --lscale 0.564622
   traj = md.load('usr-out/configS_SDS_rod_nmr208_lr15_nt10.dcd', top='usr-out/configS_SDS_rod_nmr208_lr15_nt10.psf')
   t = nv.MDTrajTrajectory(traj)
   view = nv.NGLWidget(t)
   view.add_representation('spacefill', selection='.SO3O', color='yellow', radius=1.234)
   view.add_representation('spacefill', selection='.CH2C', color='cyan', radius=1.074)
   view.add_representation('spacefill', selection='.CH3', color='cyan', radius=0.955)
   view

**Rotate the view in order to see the rod assembly oriented along the OZ axis!**

Let us now check all the generated files in ``usr-out``:

.. code-block:: ipython3

   !ls usr-out

5. Staged equilibration for a 'ball'
------------------------------------

In the following exercise we will briefly equilibrate a small SDS micelle ('ball') in aqueous solution and perform analyses of

- the radius of gyration of the micelle

- the water content inside the micelle

- mass density and scattering-length-density (SLD) profiles

Now switch to SDS_DPD_Tutorial_2.ipynb
--------------------------------------
