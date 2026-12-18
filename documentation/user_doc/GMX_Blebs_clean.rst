Generating bleb LNP structures
==============================

If necessary, follow the Shapespyer installation instructions: `https://simnavi.gitlab.io/shapespyer.io/installation.html <https://simnavi.gitlab.io/shapespyer.io/installation.html>`__

Motivation
----------

Bleb lipid nanoparticles (LNPs) are specialized delivery systems characterized by protrusions in the shape of "blebs" that contain an aqueous core surrounded by a lipid bilayer and aimed at delivering mRNA cargos. These structures, often induced by optimized composition with ionizable lipids and specific buffer conditions, improve stability, protect RNA from degradation, and enhance transfection efficiency compared to conventional unilamellar LNPs based on simpler liposomes.

Learn more about bleb-like LNPs observed in Cryo-TEM here:

`https://www.nanoimagingservices.com/about/blog/the-bleb-blog-a-deep-dive-with-cryo-tem <https://www.nanoimagingservices.com/about/blog/the-bleb-blog-a-deep-dive-with-cryo-tem>`__

This tutorial illustrates the creation of symmetrical bleb structres resembling dumbbells.

For clarity of visualisation, below we exemplify the two stage protocol with SDS surfactant (which is not a lipid and the bleb arrangements of SDS won't be stable!).

.. image:: images/Blebs_SDS_400x600.png
   :alt: Blebs_SDS

Two stage generation
--------------------

Like any lipid based structure, blebs are formed by lipid bilayers, with inner and outer monolayers (leaflets). That is, two hemispherical liposomes are fused in the mid region so that they share a portion of the bilayer. Therefore, it is convenient to split the generation of the interior and exterior leaflets and then combine them into the overall bleb structure.

1. Generating the inner blebs with shared fused bilayer
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The following command will generate the inner bleb structure:

.. code-block:: ipython3

   import numpy as np
   import nglview as nv
   from nglview import NGLWidget
   from nglview.datafiles import GRO

   # layout control
   from ipywidgets import Layout, Box, interact

   box_layout = Layout(display='flex',
                       flex_flow='column',
                       width='100%') #save the box_layout for all visualisations

.. code-block:: ipython3

   !shape -i inp/config_smiles_SO4C12.gro -x .gro -o config -s blebs -r SDS --rmin 2.5 -t 5  --offset=[0,0,0] --rev
   !ls config_SDS_blebs*

.. code-block:: ipython3

   view = nv.show_structure_file('config_SDS_blebs_nmr616_lr31_cr25A_nt5_rev_offs-x0y0z0A.gro', gui=True)
   # uncomment next line if the GUI menus don't pop up!
   view.gui_style = "NGL"

   #view.control.spin([0, 0, 1], np.pi)
   view.control.spin([0, 0.7071, 0.7071], np.pi)
   view

**NOTE:** As in other tutorials, we use a single template SDS molecule obtained from SMILES string as input.

**NOTE:** The script generates two **unfinished** spheres with an appropriate distance between their centers. Certain number of rings in each sphere-to-be are skipped in the mid region between them, being replaced by a round bilayer section mimicking the result of bilayer fusion, so that the fused bilayer fills in the gap between the two hemispheres forming the blebs.

**NOTE** Use sliders *clipNear* and *clipFar* in NGLView Settings (click the *gears* icon) for cross-sectional view.

The following options were used:

- ``-s`` (or ``--stype``) to specify ``blebs`` as the shape type to generate,

- ``--rmin`` sets the inner radius (nm) of both hemispherical blebs,

- ``-t`` (or ``--turns``) determines how many turns (rings) to skip to form the hemispheres (rather than spheres),

- ``--offset`` instructs the script to put the center of the entire generated structure at specified coordinates, in this case at the origin.

2. Generating the outer leaflet in the form of a dumbbell
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

To accomplish the above created monolayer blebs with an appropriate outer shell, we will need to do a bit of trial and error. It is difficult to predict exactly the geometrical properties of the outer shell because in general the composition of both the inner and oter layers can be set arbitrarily by the user. Therefore, we will vary the atributes of the following command iteratively and then check visually if the result of combining the two generated structures is satisfactory.

**NOTE:** The script ``shape`` with option ``-s dbell`` will generate a dumbbell shape comprising two unfinished spheres murged in a single dumbbell structure, this time lacking the fused bilayer portion in between.

In this case we can estimate the inner radius of the outer hemispheres by adding 2 nm (roughly the head-to-tail length of the stretched SDS molecule) to the initial radius, i.e. using option ``--rmin=4.5``. As above, we will use option ``-t`` to define the number of turns (rings) in the original spheres to skip in the mid region between them. To start with, let us try ``-t 6``.

.. code-block:: ipython3

   !shape -i inp/config_smiles_SO4C12.gro -x .gro -o config -s dbell -r SDS --rmin 4.5 -t 6 --offset=[0,0,0]
   !ls config_SDS_dbell*

.. code-block:: ipython3

   view = nv.show_structure_file('config_SDS_dbell_nmr1870_lr57_cr45A_nt6_offs-x0y0z0A.gro', gui=True)
   view.add_component('config_SDS_blebs_nmr616_lr31_cr25A_nt5_rev_offs-x0y0z0A.gro')

   # uncomment next line if the GUI menus don't pop up!
   view.gui_style = "NGL"

   #view.control.spin([0, 0, 1], np.pi)
   view.control.spin([0, 0.7071, 0.7071], np.pi)
   view

We see that ``rmin = 4.5`` was a good choice but cutting 6 rings from the original spherical arrangments was insufficient for matching the inner blebs created above (not the gaps between the two leaflets at the top and the bottom).

The user is advised to vary the value for ``-t`` option and find the sweetspot on their own. The image below illustrates the outcome.

.. image:: images/NGLView_Dbells_SDS_t8_655x450.png
   :alt: Blebs_SDS

**NOTE:** If one chooses ``-t 5`` or lower value, the generated outer shell will contain too many atom for NGLView to handle (due to more rings included in the mid-region), so the structure will look incomplete. It is clear though that in the given case one needs to increase the value above ``-t 6``.

.. code-block:: ipython3

   #
