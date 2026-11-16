Radial density rescaling
========================

``scripts/ana_trajectory_den_scale.py`` can write geometrically rescaled
copies of radial number-density (``nden``), mass-density (``mden``), and
neutron scattering-length-density (``nsld``) profiles. The original, unscaled
files are always written as well. Raw histograms, cluster distributions, and
planar Z-density profiles are not rescaled.

Two mutually exclusive transformations are available:

* ``--rescale FACTOR`` keeps the inner edge of each profile fixed.
* ``--rescale-centered FACTOR`` keeps the centre of each profile's radial
  range fixed.

For the first two methods, the common range factor must satisfy

.. math::

   0.5 \le s \le 2.0.

Values below one contract the occupied radial range, one leaves its extent
unchanged, and values above one expand it.

Profile-specific occupied ranges
--------------------------------

The trajectory analysis first averages each density profile over the selected
frames. Every averaged profile is then treated independently. For a profile
with bin width :math:`\Delta r`, let :math:`i_0` and :math:`i_1` be its first
and last bins whose density magnitude is greater than the numerical tolerance.
Using the magnitude is important because an SLD value may be negative.

For a bin centred at :math:`r_i`, its inner and outer boundaries are

.. math::

   r_{i,\mathrm{in}} = r_i - \frac{\Delta r}{2}, \qquad
   r_{i,\mathrm{out}} = r_i + \frac{\Delta r}{2}.

The occupied range is defined by the outer boundaries of the endpoint bins:

.. math::

   R_{\min} = r_{i_0,\mathrm{in}}, \qquad
   R_{\max} = r_{i_1,\mathrm{out}}, \qquad
   L = R_{\max} - R_{\min}.

Bins outside :math:`[R_{\min},R_{\max}]` are omitted from the rescaled file.
Zero bins between :math:`i_0` and :math:`i_1` remain in the output, so gaps
inside a profile are not collapsed. Consequently, different atomic species or
groups can have different :math:`R_{\min}`, :math:`R_{\max}`, and rescaled
radial coordinates even though they use the same factor :math:`s`.

Inner-edge-anchored rescaling
-----------------------------

The ``--rescale`` method fixes :math:`R_{\min}` and maps every bin centre and
boundary according to

.. math::

   r' = R_{\min} + s\left(r-R_{\min}\right).

Therefore,

.. math::

   R'_{\min}=R_{\min}, \qquad
   R'_{\max}=R_{\min}+sL, \qquad
   \Delta r'=s\Delta r.

This transformation changes the outer extent while leaving the profile's
original inner boundary unchanged.

For example:

.. code-block:: bash

   uv run python scripts/ana_trajectory_den_scale.py \
     -i trajectory.dcd -r reference.gro \
     --rnames DOPC,DPPC,CHL \
     -d nden,mden,nsld -g 0,12,0.1 \
     --rescale 0.8

An additional output name has the factor inserted between the density type and
profile name:

.. code-block:: text

   trajectory_nden_rscale-0.8_MCOM_DOPC_avr.dat

The corresponding unscaled file remains
``trajectory_nden_MCOM_DOPC_avr.dat``.

Centre-anchored rescaling
-------------------------

The ``--rescale-centered`` method fixes the centre of the original occupied
range,

.. math::

   R_c = \frac{R_{\min}+R_{\max}}{2},

and maps every bin centre and boundary according to

.. math::

   r' = R_c + s\left(r-R_c\right).

The transformed endpoints and bin width are

.. math::

   R'_{\min}=R_c-\frac{sL}{2}, \qquad
   R'_{\max}=R_c+\frac{sL}{2}, \qquad
   \Delta r'=s\Delta r.

Thus the inner and outer edges move by equal distances in opposite directions,
while the midpoint remains :math:`R_c`.

Radial coordinates cannot be negative. A centred expansion is therefore valid
only when

.. math::

   R'_{\min}=R_c-\frac{sL}{2} \ge 0.

Equivalently, for :math:`L>0`,

.. math::

   s \le \frac{2R_c}{L}
     = \frac{R_{\min}+R_{\max}}{R_{\max}-R_{\min}}.

The script rejects a profile if the requested centred transformation would
place its inner boundary below zero.

For example:

.. code-block:: bash

   uv run python scripts/ana_trajectory_den_scale.py \
     -i trajectory.dcd -r reference.gro \
     --rnames DOPC,DPPC,CHL \
     -d nden,mden,nsld -g 0,12,0.1 \
     --rescale-centered 0.8

Centred outputs are distinguished from inner-edge-anchored outputs:

.. code-block:: text

   trajectory_nsld_rscale-centered-0.8_UAGRS_avr.dat

Density and uncertainty transformation
--------------------------------------

Changing radial coordinates changes the volume represented by a bin. For the
original spherical shell,

.. math::

   V_i = \frac{4\pi}{3}
   \left(r_{i,\mathrm{out}}^3-r_{i,\mathrm{in}}^3\right),

and for its transformed shell,

.. math::

   V'_i = \frac{4\pi}{3}
   \left({r'}_{i,\mathrm{out}}^3-{r'}_{i,\mathrm{in}}^3\right).

The amount represented by each shell is preserved separately:

.. math::

   \rho'_i V'_i = \rho_i V_i.

Hence the rescaled density is

.. math::

   \rho'_i = \rho_i\frac{V_i}{V'_i}
   = \rho_i
   \frac{r_{i,\mathrm{out}}^3-r_{i,\mathrm{in}}^3}
        {{r'}_{i,\mathrm{out}}^3-{r'}_{i,\mathrm{in}}^3}.

The common factor :math:`4\pi/3` cancels. The same positive volume ratio is
applied to standard deviations and standard errors because they have the same
units as the density. This formulation applies equally to positive densities
and signed SLD profiles.

Behaviour summary
-----------------

.. list-table::
   :header-rows: 1
   :widths: 28 36 36

   * - Property
     - ``--rescale``
     - ``--rescale-centered``
   * - Fixed radius
     - :math:`R_{\min}`
     - :math:`R_c`
   * - Transformed range
     - :math:`[R_{\min},R_{\min}+sL]`
     - :math:`[R_c-sL/2,R_c+sL/2]`
   * - Bin width
     - :math:`s\Delta r`
     - :math:`s\Delta r`
   * - Exterior zero bins
     - Omitted
     - Omitted
   * - Interior zero bins
     - Retained
     - Retained
   * - Shell content
     - Preserved
     - Preserved
   * - Additional constraint
     - :math:`0.5\le s\le2.0`
     - :math:`0.5\le s\le2.0` and :math:`R'_{\min}\ge0`

The two CLI options are mutually exclusive. Direct callers of ``ana_traj()``
can select the same modes with the ``scheme`` keys ``rescale`` and
``rescale_centered``, respectively.
