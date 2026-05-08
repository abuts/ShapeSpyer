.. _shape.py:

**shape[.py]**
==============

The script generates a molecular structure of the requested shape.
It takes three mandatory arguments:

``--inp <input_config_file>``

``--out <output_file_name>``

``--rnames <rnames>``

``--stype <shape>``

All other arguments are optional and control different *non-default* aspects of
both the input and output (e.g. separate directories for input and output files),
but also possible alternations in the created shape.

.. note::
    By default the output configuration file will adopt the same extension
    as the input file (normally *.gro*). In order to alter the output format, one has
    to provide an extra (optional) argument:

    ``--xout <output_extension>``

This page explains how to invoke the script on the command line, i.e. in the terminal
window, and describes all the available options that can be fed to the script in
the form of short or long arguments supplied with the relevant values where necessary.

Usage
-----

**shape -i <INP> -o <OUT> -r <RNAMES> -s <SHAPE> [options]**

In order to see the help page, type the following command and press 'Enter'.

.. code-block:: text
        
    $ shape -h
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

    usage: shape -i <INP> -o <OUT> -r <RNAMES> -s <SHAPE> [options]

    options:
    -h, --help           show this help message and exit
    -y, --yaml YAML      use a .yaml file to read-in options (instead of command line arguments)
    -v, --verbose        switch to verbose output with additional info
    -d, --dio IODIR      directory or list of two directories for input/output files {'.'*}; example: '--dio=inp,out'
    -b, --box IBOX       input file specifying box dimensions (3 values) or cell matrix (9 values) {shape.box*/<name>.box}
    -i, --inp IFILE      input configuration file containing molecule(s) coordinates {config_inp.gro*/<finame>.gro/<finame>.xyz/CONFIG(*)/FIELD(*)}
    -o, --out ONAME      base name of the output configuration file without extension {config_out*/<foname>.gro}
    -x, --xout OEXT      output configuration file extension {.gro*/.xyz/.pdb/.dlp/.dlm}; NOTE: .dlp/.dlm not used in filename
    -m, --molids MOLIDS  list of residue (molecule) indices to pick up from input {1*}; example: '--molids=[1,3]'
    -r, --rnames RNAMES  list of residue (molecule) names to pick up from input {ANY*}; example: 'SDS,CTAB'
    --resnames RESNAMES  ALIAS for '--rnames': list of residue (molecule) names to pick up from input {ANY*}; example: 'SDS,CTAB'
    -s, --stype STYPE    geometrical shape to create {ring*/rod/ball/ves/bilayer/monolayer/lcub/lbcc/lfcc/lhcp}
    -l, --lring LRING    number of molecules in the largest ring in the output structure (>9) {0*}
    -t, --turns TURNS    number of full turns in a 'rod', i.e. stack of rings {0*}
    -f, --fill FILL      type of molecules' placement for filling in the 'ball' or 'ves' structures {rings*/fibo}
    -n, --nmols NMOLS    number molecules (or list of #) to use for layer(s) in 'ball' or 'ves' structures ('--fill=fibo' only) {10*}
    --mint MINT          'interior' atom indices (one per input species), closer to the structure center {0*}; example: '41,40'
    --mext MEXT          'exterior' atom indices (one per input species), farther from the structure center {N-1*}; example: '0,16'
    --dmin DMIN          minimum distance between 'bone' atoms in the generated structure {0.5* nm}
    --rmin RMIN          radius or list of radii of inner bounding sphere(s) in the center of 'ball', 'ves' or 'rod' {0.25* nm}
    --layers LAYERS      number of (mono-)layers in the output 'ves' structure and scaling factors for 'dmin' and 'rmin' {1*, [1,1,1]}
    --frc FRC            average fractions of the input compounds in the structure
    --fracs FRACS        ALIAS for '--frc': average fractions of the compounds in the structure; example: '[0.4,0.6]'
    --sbuff SBUFF        solvation buffer size around the generated structure {1.0* nm}
    --origin ORIGIN      either COG, COM or COB (center of bounding box) to be placed at the origin {'cog'*,'com','cob'}
    --offset OFFSET      offset (shift) for the structure's origin {[0,0,0]*}
    --alpha ALPHA        initial azimuth angle (in XY plane), for molecules on the 'equator' ring (0,...,360) {0.0* degrees}
    --theta THETA        initial altitude angle (towards OZ axis), for molecules on the 'equator' ring (0,...,180) {0.0* degrees}
    --nside NSIDE        number of molecules on the side of a bilayer
    --zsep ZSEP          minimum z-separation between molecules in different leaflets of a bilayer
    --ldpd LDPD          DPD length scale of input/output configuration files in nm {0.1 nm}; only needed for DL_MESO
    --fxz                use 'XZ-flattened' initial molecule orientation to minimise its tangential 'spread'
    --rev                reverse 'internal' <-> 'external' atom indexing in all picked-up molecules
    --nl NL              single number or a list of 3 numbers for repeating lattice unit cells {1*}
    --rcut RCUT          cutout radius or two radii for extracting a subset of nodes from the generated lattice (around the central node) {0.25* nm}

    End of help (nothing done)


..
    automodule:: shape    :members:    :undoc-members:    :show-inheritance:
