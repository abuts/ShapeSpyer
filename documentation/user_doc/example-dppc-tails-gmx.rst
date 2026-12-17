.. _GMX_DPPC_Tails:

.. sectionauthor:: 
  Andrey Brukhno

**GMX: Aligning Lipid Tails**
=============================

**Author: Andrey Brukhno**

.. note::
  **Interactive Jupyter notebooks** for this example can be found in ``shapespyer/examples/GMX_DPPC_Tails/``.
  In case the user alters and/or breaks the code in iPython code blocks, **reference tutorial pages**
  can be found in the same folder or here: :doc:`GMX_DPPC_Tails_Tut <GMX_DPPC_Tails>`
  
.. toctree::
   :hidden:

   GMX_DPPC_Tails

.. note::
  If necessary, follow the Shapespyer installation instructions:
  https://simnavi.gitlab.io/shapespyer.io/installation.html

Motivation
~~~~~~~~~~

For creating a usable initial structure containing lipids, be it a
vesicle or a planar bilayer, it is beneficial to start with template
lipid molecules in which hydrophobic (hydrocarbon) tails are initially
brought together and, preferably, aligned with respect to each other.
The issue is especially profound when the template lipid 3D
configuration originates from the canonical SMILES string, where the
lipid tails are normally spread out, as illustrated below.

.. image:: images/DPPC_tails.png
  :alt: DPPC tails

Here we describe a straightforward procedure of bringing lipid tails
together by using ``distance restraints`` in a relatively short Gromacs
simulation for a single (template) lipid molecule.

Distance restraints
~~~~~~~~~~~~~~~~~~~

The basic idea is to add so-called ‘distance restraints’ between
carefully selected atom pairs on the lipid molecule. We exemplify this
in the case of a DPPC lipid for which a modified topology file
(**DPPC_PRB.itp**) contains additional section specifying the pairwise
atom restraints as follows, see Gromacs documentation for additional
details.

.. code:: text

   ;[ distance restraints ]
         1     84   10     2.4  2.6  1000.00  1000.00  ; N - C216
         1    127   10     2.4  2.6  1000.00  1000.00  ; N - C316
        84    127   10     0.4  0.6  1000.00  1000.00  ; C216 - C316
        78    121   10     0.4  0.6  1000.00  1000.00  ; C214 - C314
        72    115   10     0.4  0.6  1000.00  1000.00  ; C212 - C312
        66    109   10     0.4  0.6  1000.00  1000.00  ; C210 - C310

Workflow
~~~~~~~~

The simulation workflow is virtually the same as is normal for
pre-equilibration with position restraints.

Switch to ``shapespyer/examples/GMX_DPPC_tails``. The necessary input
files are found in ``./inp``, whereas the topology (``*.itp``) files are
located in ``./toppar``.

Start with a single DPPC molecule in ``DPPC1.gro`` and solvate it in
water without adding any ionic species (unnecessary for a zwitterionic
lipid).

.. code:: text

   > cp inp/DPPC1.gro ./

   > gmx-setup-equil DPPC1.gro DPPC 130

   > ls
   DPPC1.gro  DPPC1-wspce.gro  DPPC1-wTIP3.gro  DPPC1-wTIP3.top toppar

Now you can run a restrained pre-equilibration simulation in 4 stages
(using 8 logical CPU cores in total).

.. code:: text

   > cp inp/DPPC1-wTIP3*.mdp ./

   > gmx-equilibrate DPPC1-wTIP3 0 3 8

The latter command will iterate through four stages (one energy
minimization, two NVT and one NPT), after which the results will be
stored in subdirs: ``eq0``, ``eq1``, ``eq2`` and ``eq3``. The trajectory
files (``eq?/DPPC1-wTIP3-eq?.xtc``) will contain plenty of lipid
conformations to choose from for the initial template DPPC 3D structure.

**NOTE:** You can view the trajectories and check the relevant distances
between C-atoms on the two DPPC tails in VMD (a simulation visualisation
software), from where you can also store the chosen conformation to a
separate GRO file.

Below you can use NGLView to visualise the final conformations obtained
at each of the stages (merely change the stage index in the GRO
path/file name).

.. code:: ipython3

    import numpy as np
    import nglview as nv
    from nglview import NGLWidget
    from nglview.datafiles import GRO
    # layout control
    from ipywidgets import Layout, Box
    
    # box_layout = Layout(display='flex',
    #                     flex_flow='column',
    #                     width='100%') #save the box_layout for all visualisations
    
    view = nv.show_structure_file('eq1/DPPC1-wTIP3-eq1.gro', gui=True)
    # uncomment next line if the GUI menus don't pop up!
    # view.gui_style = "NGL"
    
    #view.control.spin([0, 0, 1], np.pi)
    #view.control.spin([0, 0.7071, 0.7071], np.pi)
    view

.. code:: text

    NGLWidget()

