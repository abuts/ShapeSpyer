.. _examples:

**Examples**
============

In the simplest case of Sodium-Dodecyl-Sulfate (SDS) compound, a sample input file can look
as follows (the contents of ``SDS-single1.gro`` file found in directory ``input``):

.. code-block:: text

  $ cat input/SDS-single1.gro
  SDS single molecule (sample 1)
  42
    1SDS      S    1   5.130   5.590   3.097
    1SDS    OS1    2   5.004   5.494   3.077
    1SDS    OS2    3   5.230   5.495   3.139
    1SDS    OS3    4   5.095   5.684   3.199
    1SDS    OS4    5   5.162   5.653   2.967
    1SDS     C1    6   4.890   5.493   3.165
    1SDS    H11    7   4.798   5.497   3.101
    1SDS    H12    8   4.885   5.582   3.229
    1SDS     C2    9   4.873   5.366   3.257
    1SDS    H21   10   4.877   5.275   3.193
    1SDS    H22   11   4.958   5.360   3.326
    1SDS     C3   12   4.740   5.370   3.341
    1SDS    H31   13   4.656   5.377   3.270
    1SDS    H32   14   4.741   5.465   3.399
    1SDS     C4   15   4.703   5.256   3.443
    1SDS    H41   16   4.734   5.157   3.404
    1SDS    H42   17   4.756   5.273   3.539
    1SDS     C5   18   4.550   5.251   3.473
    1SDS    H51   19   4.494   5.257   3.377
    1SDS    H52   20   4.525   5.344   3.528
    1SDS     C6   21   4.488   5.131   3.550
    1SDS    H61   22   4.496   5.147   3.660
    1SDS    H62   23   4.378   5.133   3.532
    1SDS     C7   24   4.538   4.988   3.516
    1SDS    H71   25   4.581   4.984   3.414
    1SDS    H72   26   4.447   4.923   3.515
    1SDS     C8   27   4.636   4.929   3.620
    1SDS    H81   28   4.737   4.969   3.600
    1SDS    H82   29   4.600   4.968   3.716
    1SDS     C9   30   4.638   4.777   3.640
    1SDS    H91   31   4.555   4.736   3.580
    1SDS    H92   32   4.732   4.735   3.599
    1SDS    C10   33   4.616   4.722   3.784
    1SDS   H101   34   4.514   4.752   3.813
    1SDS   H102   35   4.613   4.612   3.781
    1SDS    C11   36   4.706   4.766   3.902
    1SDS   H111   37   4.752   4.863   3.883
    1SDS   H112   38   4.633   4.785   3.983
    1SDS    C12   39   4.811   4.672   3.963
    1SDS   H121   40   4.800   4.567   3.935
    1SDS   H122   41   4.806   4.677   4.073
    1SDS   H123   42   4.913   4.704   3.935
   8.24000   8.24000   8.24000

1. Generating a ring
--------------------

*Ring* is the simplest molecular arrangement that ``shape.py`` script can generate.
The following command will take as input file ``input/SDS-single1.gro``, create a molecular ring
structure and store the output file with the coordinates in directory ``output``.

.. code-block:: text

  $ shape.py --dio=input,output -i SDS-single1.gro -o config-SDS -x .gro -s ring -r SDS -n 10

Here we use the following options:

**--dio** option specifies two directories (folders) where to (i) find input configuration files
and (o) store output configuration files;

**-i** provides the name of the input file with the template coordinates of an SDS molecule;

**-o** and **-x** define the *base-name* and *extension* of the output file that
will contain the coordinates of all the generated molecules placed in the requested (ring)
configuration;

**-s** stands for the *shape* specification, which takes **ring** as an argument in this case;

**-r** stands for the *residue name(s)* to be found and matched in the input configuration file
(**SDS** in this case);

**-n** takes a whole number as an argument, specifying the number of molecules in the ring.

By default, the command given above will throw some information on the screen, related
to the progress made by the script (plus error messages if any), which might clutter the terminal
view. It is, however, easy to redirect this output to a *log file* by appending the command with
'**2&>1 > shape.log**' instruction (both **stdout** and **stderr** outputs will be flushed into
**shape.log** file).

The generated structure (``output/config-SDS_ring_SDS-10.gro``) can be checked in a graphical
MD visualisation software like **VMD** {link}. Below we provide its two views.

a) In the XY plane (from above):

.. image:: images/SDS-ring-N10.png
  :width: 300
  :alt: SDS ring configuration - XY in plane view

b) Along the Z axiz:

.. image:: images/SDS-ring-N10-z.png
  :width: 300
  :alt: SDS ring configuration viewed along Z axiz

2. Generating a ball
--------------------

To generate a spherical micelle, we simply replace the argument ``ring`` for ``ball`` and increase
the number of molecules to 16. Note that this number corresponds to the *max number of molecules
in the largest ring* fitting the required *ball arrangement*.

.. code-block:: text

  $ shape.py --dio=input,output -i SDS-single1.gro -o config-SDS -x .gro -s ball -r SDS -n 16 > shape-SDS-ball-16.log

In this case we chose to redirect the output ('stdout') to a log file (``shape-SDS-ball-16.log``).
The number of molecules that were generated can be found in the last line of the log file -
it is 80 in this case.

.. image:: images/SDS-ball-N16-T80.png
  :width: 300
  :alt: SDS ball configuration

...

3. Generating a rod
-------------------

Next we generate a *rod* structure - a cylindrically shaped micelle with semi-spherical caps.
This time we use keyword ``rod`` (instead of ``ring`` or ``ball``) and add the number of *turns*
along its length by using an extra option '``-t 10``'. Note that the number of molecules necessary
to form the caps is automatically adjusted to fit the arrangement.

.. code-block:: text

  $ shape.py --dio=input,output -i SDS-single1.gro -o config-SDS -x .gro -s rod -r SDS -n 16 -t 10 > shape-SDS-rod-16.log

The resulting molecular structure is illustrated below.

.. image:: images/SDS-rod-N16-T224.png
  :width: 300
  :alt: SDS ball configuration

...

