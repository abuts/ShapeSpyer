.. _GMX_POPC_CHOL_Mix:

**GMX: Relative Placement of Lipids**
=====================================

**Author: Andrey Brukhno**

.. note::
  **The Interactive Jupyter notebook** for this example can be found in ``shapespyer/examples/GMX_POPC-CHOL_Mix``.
  In case the user alters and/or breaks the code in iPython code blocks, the **reference tutorial page**
  can be found in the same folder or here: :doc:`GMX_POPC-CHOL_MIX <GMX_POPC-CHOL_Mix_Tutorial>`

.. toctree::
   :hidden:

   GMX_POPC-CHOL_Mix_Tutorial

.. note::
  If necessary, follow the Shapespyer installation instructions:
  https://simnavi.gitlab.io/shapespyer.io/installation.html

Motivation
~~~~~~~~~~

When creating spherical structures, i.e. micelles or vesicles,
comprising more than one compound (molecular type), it is important to
arrange them correctly with respect to each other. Of particular
importance are (i) their orientation and (ii) relative shifts along the
radial direction.

This tutorial clarifies the ways of controlling these aspects when using
``shape`` tool.

‘Bone director’ of a molecule
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In Shapespyer, before adding a molecule to the structure, for each
molecule a so-called ‘bone vector’, or ‘director’, is determined which,
in its turn, defines the primary axis within a molecule to be aligned
raidally or, in general, perpendicular to the (idealised) surface of the
shape to be created. By default, the ‘bone director’ connects the last
heavy (i.e. non-hydrogen) atom with the first (index = 0) heavy atom on
the molecule. These two atoms are then treated as **interior** and
**exterior** atoms, respectively, in terms of their placement within the
structure. This convention follows common molecular topology definitions
for surfactant and lipid molecules used in various force-fields (FF). In
particular, in the CHARMM(-36) FF an amphiphile topology specification
normally starts with a heavy atom on its (polar or charged) head-goup
and finishes with a terminal C-atom on its the tail (or one of the tails
for branched molecules). This way there is a direct correspondence
between the internal Shapespyer convention for the bone director and
external FF topology definitions.

To add flexibity, the ``shape`` tool accepts two arguments allowing the
user to overwrite the default:

- ``--mint`` and ``--mext`` which specify indicies of **interior** and
  **exterior** atoms on each molecule (a single value for each option
  for one molecule, or a list - for a multicomonent system). In the case
  of the basic ‘ball’ shape (i.e. spherical micelle), its interior is
  assumed to be filled with a hydrophobic phase. Therefore, the interior
  atom(s) should be chosen on hydrocarbon tail(s), and the exterior
  atoms should belong to the head-group(s) exposed to the (aqueous)
  solution. Here the terms ‘interior’ / ‘exterior’ can also mean “closer
  to” / “farther from” the center of the structure.

However, the definition of ``--mint`` and ``--mext`` needs to be
reversed for vesicles, where the internal hydrofobic layer in the
membrane is spherically distributed at some distance from the origin the
vesicle center, yet being contained in between the two hydrophilic
layers comprised of head-groups. That is, the interior cavity of a
liposome is always filled with the solution. Clearly, in this case the
radial orientation of amphiphile molecules within the innermost layer
(leaflet) is opposite to that in a micelle.

Reversing the radial order of ‘mint’ and ‘mext’ atoms can be achieved by
either (1) swapping the indices between the ``--mint`` and ``--mext``
options, or (2) merely adding ``--rev`` option while keeping the indices
the same as above (like for micelle). Note how in the latter case the
meaning of the terms ‘interior’ and ‘exterior’ remains applicatble to
the actual membrane arrangment, with ‘mint’ (‘mext’) atoms being placed
innermost (outermost) *in terms of the membrane internal structure*.

.. note:: 
  Upon creating the innermost leaflet of a (bi- or multi-layer)
  vesicle the radial order of ‘mint’ and ‘mext’ atoms is automatically
  alternated.

.. note::
  Since the *exterior* atoms are supposed to belong to
  hydrophilic head-groups, in *multicomponent* structures all ‘mext’ atoms
  (on different molecules) are placed on the same (external) surface of a
  given layer (leaflet)! In their turn, the *interior* atoms on the
  molecular species *with the longest bone director* are palced on the
  *opposite* surface that is *most distant from the exterior surface* (be
  it closer to or farther from the origin). In effect, these two atom
  types, being the most distant from each other along the normal to the
  surfaces, determine the overall thickness of a particular layer
  (leaflet)!

Mixing Cholesterol with POPC lipid
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For an instructive example, cholesterol is often present in both
naturally occuring and synthetic lipid membranes and vesicles, where it
plays a role of ‘mediator’ affecting the membranes’ rigidity, molecular
order, lipid diffusion and, thereby, membrane’s overall properties and
internal phase behaviour. Although cholesterol can be considered
amphiphilic molecule, it is mostly hydrophobic, owing to its bulky
four-ring steroid structure with a single hyrdoxyl group (-OH) on its
‘head’ ring being polar and allowing for favourable interactions with
water molecules. Therefore, in contrast to other lipids that have
bulkier head groups, e.g. phospholipids, when embedded in a bilayer,
cholesterol tends to stay in between lipid tails rather than sticking
out of the surface.

Therefore, when creating bilayers of mixed composition with cholesterol,
one has to choose ‘mext’ atoms carefully to ensure the targeted
molecular arrangement not too far from equilibrium.

.. image:: images/POPC-CHOL_aligned_arrow_230x400.png
  :alt: POPC-CHOL_aligned

Let us learn by trail and error… First, we generate a ring with inner
radius = 2.0 nm, using defaults.

.. code:: ipython3

    !shape -v -i inp/POPC-CHOL.gro -o config -x .gro -r [POPC,CHOL] -s ring --rmin 2.0 > shape.log
    !ls config*


.. code:: text

    config_POPC-CHOL_ring_lr25_cr20A.gro
    config_POPC-CHOL_ring_lr25_cr20A.gro.inp.yaml
    config_POPC-CHOL_ring_lr25_cr20A.gro.log
    config_POPC-CHOL_ring_lr25_cr20A.gro.yaml


.. code:: ipython3

    import numpy as np
    import nglview as nv
    from nglview import NGLWidget
    from nglview.datafiles import GRO
    # layout control
    from ipywidgets import Layout, Box
    
    view = nv.show_structure_file('config_POPC-CHOL_ring_lr25_cr20A.gro', gui=True)
    # uncomment next line if the GUI menus don't pop up!
    # view.gui_style = "NGL"
    view


.. code:: text    NGLWidget()

.. image:: images/POPC-CHOL_aligned_ring0_800x800.png
  :alt: POPC-CHOL_aligned_ring0


.. note:: 
  The radial order of bone atoms: ``mint`` (inner) and ``mext`` (outer).

  The O-atom on CHOL and N-atom on POPC are placed on the same exterior surface!

.. code:: ipython3

    # checking the bone vector (indices)
    !grep bone config_POPC-CHOL_ring_lr25_cr20A.gro.log


.. code:: text

    Requested shape 'bone' indices: [] ... []
    Setting molecule 'bone' indices: [130, 70] ... [0, 0] ->  [130, 70] ... [0, 0]


.. code:: ipython3

    # using non-default mint and mext indices and reversing their raial order
    !shape -v -i inp/POPC-CHOL.gro -o config -x .gro -r [POPC,CHOL] -s ring --rmin 2.0 --mint=[87,70] --mext=[0,2] --rev > shape.log
    !ls config*


.. code:: text

    config_POPC-CHOL_mi87-70_mx0-2_ring_lr25_cr20A_rev.gro
    config_POPC-CHOL_mi87-70_mx0-2_ring_lr25_cr20A_rev.gro.inp.yaml
    config_POPC-CHOL_mi87-70_mx0-2_ring_lr25_cr20A_rev.gro.log
    config_POPC-CHOL_mi87-70_mx0-2_ring_lr25_cr20A_rev.gro.yaml
    config_POPC-CHOL_ring_lr25_cr20A.gro
    config_POPC-CHOL_ring_lr25_cr20A.gro.inp.yaml
    config_POPC-CHOL_ring_lr25_cr20A.gro.log
    config_POPC-CHOL_ring_lr25_cr20A.gro.yaml


.. code:: ipython3

    view = nv.show_structure_file('config_POPC-CHOL_mi87-70_mx0-2_ring_lr25_cr20A_rev.gro', gui=True)
    # uncomment next line if the GUI menus don't pop up!
    # view.gui_style = "NGL"
    view


.. code:: text    NGLWidget()

.. image:: images/POPC-CHOL_aligned_ring1_800x800.png
  :alt: POPC-CHOL_aligned_ring1


.. note:: 
  The radial order of bone atoms has been reversed: ``mint`` (outer) and ``mext`` (inner).

  The O-atom on CHOL and N-atom on POPC are *still* placed on the same surface (now interior)!

.. code:: ipython3

    # altering mext index for P-atom on DOPC
    !shape -v -i inp/POPC-CHOL.gro -o config -x .gro -r [POPC,CHOL] -s ring --rmin 2.0 --mint=[87,70] --mext=[19,2] --rev > shape.log
    !ls config*


.. code:: text

    config_POPC-CHOL_mi87-70_mx0-2_ring_lr25_cr20A_rev.gro
    config_POPC-CHOL_mi87-70_mx0-2_ring_lr25_cr20A_rev.gro.inp.yaml
    config_POPC-CHOL_mi87-70_mx0-2_ring_lr25_cr20A_rev.gro.log
    config_POPC-CHOL_mi87-70_mx0-2_ring_lr25_cr20A_rev.gro.yaml
    config_POPC-CHOL_mi87-70_mx19-2_ring_lr25_cr20A_rev.gro
    config_POPC-CHOL_mi87-70_mx19-2_ring_lr25_cr20A_rev.gro.inp.yaml
    config_POPC-CHOL_mi87-70_mx19-2_ring_lr25_cr20A_rev.gro.log
    config_POPC-CHOL_mi87-70_mx19-2_ring_lr25_cr20A_rev.gro.yaml
    config_POPC-CHOL_ring_lr25_cr20A.gro
    config_POPC-CHOL_ring_lr25_cr20A.gro.inp.yaml
    config_POPC-CHOL_ring_lr25_cr20A.gro.log
    config_POPC-CHOL_ring_lr25_cr20A.gro.yaml


.. code:: ipython3

    view = nv.show_structure_file('config_POPC-CHOL_mi87-70_mx19-2_ring_lr25_cr20A_rev.gro', gui=True)
    # uncomment next line if the GUI menus don't pop up!
    # view.gui_style = "NGL"
    view




.. code:: text    NGLWidget()

.. image:: images/POPC-CHOL_aligned_ring2_800x800.png
  :alt: POPC-CHOL_aligned_ring2


.. code:: ipython3

    # altering mext index for one of the O-atoms on DOPC (in the bridging glycole)
    !shape -v -i inp/POPC-CHOL.gro -o config -x .gro -r [POPC,CHOL] -s ring --rmin 2.5 --mint=[87,70] --mext=[29,2] --rev --fxz  > shape.log
    !ls config*


.. code:: text

    config_POPC-CHOL_mi87-70_mx0-2_ring_lr25_cr20A_rev.gro
    config_POPC-CHOL_mi87-70_mx0-2_ring_lr25_cr20A_rev.gro.inp.yaml
    config_POPC-CHOL_mi87-70_mx0-2_ring_lr25_cr20A_rev.gro.log
    config_POPC-CHOL_mi87-70_mx0-2_ring_lr25_cr20A_rev.gro.yaml
    config_POPC-CHOL_mi87-70_mx19-2_ring_lr25_cr20A_rev.gro
    config_POPC-CHOL_mi87-70_mx19-2_ring_lr25_cr20A_rev.gro.inp.yaml
    config_POPC-CHOL_mi87-70_mx19-2_ring_lr25_cr20A_rev.gro.log
    config_POPC-CHOL_mi87-70_mx19-2_ring_lr25_cr20A_rev.gro.yaml
    config_POPC-CHOL_mi87-70_mx29-2_ring_lr31_cr25A_fxz_rev.gro
    config_POPC-CHOL_mi87-70_mx29-2_ring_lr31_cr25A_fxz_rev.gro.inp.yaml
    config_POPC-CHOL_mi87-70_mx29-2_ring_lr31_cr25A_fxz_rev.gro.log
    config_POPC-CHOL_mi87-70_mx29-2_ring_lr31_cr25A_fxz_rev.gro.yaml
    config_POPC-CHOL_ring_lr25_cr20A.gro
    config_POPC-CHOL_ring_lr25_cr20A.gro.inp.yaml
    config_POPC-CHOL_ring_lr25_cr20A.gro.log
    config_POPC-CHOL_ring_lr25_cr20A.gro.yaml


.. code:: ipython3

    view = nv.show_structure_file('config_POPC-CHOL_mi87-70_mx29-2_ring_lr31_cr25A_fxz_rev.gro', gui=True)
    # uncomment next line if the GUI menus don't pop up!
    # view.gui_style = "NGL"
    view


.. code:: text    NGLWidget()

.. image:: images/POPC-CHOL_aligned_ring3_800x800.png
  :alt: POPC-CHOL_aligned_ring3


.. note:: 
  The O-atom on CHOL and O-atom on POPC (glycole) are now placed
  on the same surface! **But** we had to allow for extra room in the
  cavity by increasing the inner radius.

.. note:: 
  We added ``--fxz`` flag to flatten the molecules into XZ plane
  (i.e. maximise their projections on XZ) to also allow for more space
  between the molecules in XY plane.

Update the loaded config file in the NGLView above!
