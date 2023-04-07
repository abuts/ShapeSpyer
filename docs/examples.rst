.. _examples:

**Examples**
============

The provided hands-on examples can be found in directory ``shapespyer/examples``.


Prerequisites
-------------

In order to be able to successfully progress through the example cases, the user should ensure that

- Gromacs version 2018+ (using modern ``gmx`` wrapper) is installed
- Sufficient computational resources are available on the system: 
  at least 8 logical CPU threads and RAM of at least 8 GB.
- Alternatively, the user might want to run simulations on a remote HPC cluster (perhaps, after 
  the system preparation done on a local workstation), in which case the script ``gmx-equilibrate.bsh`` 
  needs to be either called from the HPC queue submission script(s) or modified by the user accordingly.
- Upon downloading and unpacking the package, the user is advised to add the ``shapespyer/scripts`` directory 
  to user's environment variable called ``PATH``, so that all the scripts can be automatically found 
  and launched by the system. For example, assuming that the package was unpacked into user's ``$HOME`` 
  directory, one can enter the following command in a terminal, or add it to user's ``.bashrc`` file:

``export PATH=$PATH:$HOME/shapespyer/scripts``



Workflow tasks
--------------

The directory contains exemplar case studies using the Shapespyer workflow with inputs and outputs 
for relatively simple surfactant systems, covering the following tasks:

0. Getting 3D coordinates for a molecule from a SMILES string

1. Arranging molecules in a planar disk, or '*ring*', configuration (start with SDS example)

2. Generating a spherical micelle, or a monolayer '*ball*' (start with SDS example)

3. Generating a cylindrical stack, or a monolayer '*rod*' topped with caps

4. Staged equilibration and analyses


Directory structure
-------------------

Each case study is self-contained and resides in its own subdirectory wherein the user will 
find the following subdirectories:

'**inp**' containing the required input files:

- ``*.sml`` - SMILES strings (e.g. ``smiles_CTA10.sml``)
- ``*.gro`` - molecule 3D coordinates (e.g. ``CTA10-single.gro``)

'**out**' containing sample output files generated based on inputs in '**inp**' directory

'**equil**' where user can run a relatively short equilibration on pre-generated structures

'**equil0**' containing reference files to compare with

'**equil0/toppar**' providing Gromacs-formatted files that define topologies (``<species>.itp``), 
force-fields (``forcefield.itp``) and MD simulation parameters (``equil*.mdp``), 
but also seeding coordinate files for ionic species (``single_ion*.gro``).


The workflow is illustarted with test-bed case studies on surfactants in aqueous solution. 

**Example1:** :doc:`SDS <example1>`

**Example2:** :doc:`CTAB <example2>`

**Example3:** :doc:`mixed SDS-CTAB <example3>`

