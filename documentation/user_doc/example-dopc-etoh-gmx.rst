.. _GMX_DOPC_ETOH:

.. sectionauthor:: 
  Andrey Brukhno

**GMX: DOPC vesicle in Water + Ethanol**
========================================

**Author: Andrey Brukhno**

.. note::
  **Interactive Jupyter notebooks** for this example can be found in 
  ``shapespyer/examples/GMX_DOPC_ETOH/``.
  In case the user alters and/or breaks the code in iPython code blocks, **reference tutorial page**
  can be found in the same folder or here: :doc:`GMX_DOPC_ETOH_TUT <GMX_DOPC_ETOH_Tutorial>`
  
.. toctree::
   :hidden:

   GMX_DOPC_ETOH_Tutorial

.. note::
  If necessary, follow the Shapespyer installation instructions:
  https://simnavi.gitlab.io/shapespyer.io/installation.html

Motivation
~~~~~~~~~~

.. image:: images/ETOH_smiles.png
  :width: 300
  :alt: Ethanol

Ethanol is a versatile ``green`` solvent used in lipid sample
preparation to dissolve, extract, and analyze lipids, particularly as an
alternative to hazardous chlorinated solvents. It is also essential in
lipid nanoparticle (LNP) formation, protein precipitation for
lipidomics, and as a storage preservative. In lipid nanoparticle (LNP)
formulation, ethanol acts as a solvent for lipid components in the
**ethanol injection method**, facilitating the formation of liposomes
and LNPs, typically by forming a ‘core’ with nucleic acids when mixed
with water. It effectively dissolves lipids and aids in creating small,
stable particles, although it can destabilize membrane structures if not
removed promptly.

The **injection method** (adding water to the buffer with lipids in
ethanol and nucleic acid) aims to remove ethanol from the solution
completely. However, at the latest stages it is difficult to charge
about the (trace) amounts of ethanol possibly still remaining in the
aqueous solution or trapped in between the bilayer leaflets.

Therfore, it is important to be able to model lipid systems in an
aqueous solution containing ethanol. This tutorial illustrates how to
add small amounts of ethanol into the lipid vesicle structure and, then,
to the solution too.

General workflow
~~~~~~~~~~~~~~~~

1. Create a lipid vesicle structure with trace amounts of ethanol.

2. Add additional ethanol molecules into the simulation box to (later)
   mix with water.

3. Add ionic species if necessary.

4. Add water to the system to solvate the vesicle and fill in the box.

From other tutorials it is clear that normally one can combine and do
steps 3 and 4 in one go, by using **gmx-setup-multi** tool which adds
ionic species and then solvates the structure. So, the addition of a
*cosolvent* like ethanol can be done straight after creating the initial
structure (which can also contain some ethanol).

1. Creating DOPC lipid vesicles with 5% of ethanol near the mid-surface.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Switch to ``shapespyer/examples/GMX_DOPC_ETOH``. The necessary input
files are found in ``./inp``, whereas the topology (``*.itp``) files are
located in ``./toppar``.

For input we will use a configuration file containing one DOPC and one
ETOH molecule(s): ``inp/config_DOPC-ETOH.gro``. Run the following
command to obtain a vesicle with inner radius of 5 nm.

.. code:: ipython3

    !shape -v -i inp/config_DOPC-ETOH.gro -o config -x .gro -r [DOPC,ETOH] --mext [84,0] --mint [0,8] -s ves --fill=fibo --rmin [5.0,8.5] --nmols=[745,1535] --sbuf 3.0 --fracs=[95,5] > shape_DOPC-ETOH_ves_rev.log
    !ls config*


.. code:: text

    config_DOPC-ETOH_mi0-8_mx84-0_frc95x5_ves_nmf2280-745-1535_cr50-85A_dm5.66-6.7A_sb30A.gro
    config_DOPC-ETOH_mi0-8_mx84-0_frc95x5_ves_nmf2280-745-1535_cr50-85A_dm5.66-6.7A_sb30A.gro.inp.yaml
    config_DOPC-ETOH_mi0-8_mx84-0_frc95x5_ves_nmf2280-745-1535_cr50-85A_dm5.66-6.7A_sb30A.gro.log
    config_DOPC-ETOH_mi0-8_mx84-0_frc95x5_ves_nmf2280-745-1535_cr50-85A_dm5.66-6.7A_sb30A.gro.yaml


In the above command we chose reasonable ``mint`` and ``mext`` indices
for both compounds and specified number fractions of ``95:5 %``,
correspondingly. The number of molecules ``nmols`` in the internal and
external layers should correspond to a stable spheroid vesicle (after
equilibration), and the solvation buffer ``--sbuf=3.0`` nm should be
sufficient to ensure that the periodic images of the vesicle effectively
do not interact with each other.

2. Inserting additional ethanol molecules to make solution with approximately 10% of ethanol.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

First, we need to estimate how many water molecules would be added
*without* ethanol:

.. code:: ipython3

    !gmx-setup-multi config_DOPC-ETOH_mi0-8_mx84-0_frc95x5_ves_nmf2280-745-1535_cr50-85A_dm5.66-6.7A_sb30A.gro DOPC,ETOH 138,9
    !ls *gro


.. code:: text

    
    ////////////////////////////////////////////////////////////////////////////////
    //                                                                            //
    //   Workflow for creating Gromacs inputs for complex multicomponent systems //
    //   by Dr Andrey Brukhno - 2020-2024, Daresbury Laboratory, SCD, STFC, UKRI  //
    //                                                                            //
    ////////////////////////////////////////////////////////////////////////////////
    
    
    Requested solute name(s): [DOPC ETOH] # 2
    Solute(s) atom number(s): [138 9] # 2
    Initially species C-ions: # 0 - [] # ( 0 )
    Species C-ions: # 0 - [] # ( 0 )
    
    Now creating topology template based on the parameters given ...
    
    Found molecule number(s): [2148 132] <-> [DOPC ETOH]
    Counter-ions to be added: [] <-> []
    Salt pairs to be added:   0 [NAT CLA]
    
    
    Summary of added ions: [] <- []:[]
    
    The solute will be solvated with 'TIP3' water model - standard in CHARMM FF.
    The task-name 'DOPC2148-ETOH132-wTIP3' will be used - more actions to follow.
    
    Template topology file has been generated!
    
    'config_DOPC-ETOH_mi0-8_mx84-0_frc95x5_ves_nmf2280-745-1535_cr50-85A_dm5.66-6.7A_sb30A.gro' -> 'DOPC2148-ETOH132.gro'
    
    Now working on configuration file DOPC2148-ETOH132.gro ...
    
    ////////////////////////////////////////////////////////////////////////////////
    //                                                                            //
    //   Workflow for creating Gromacs inputs for a one-component solute system   //
    //   Adding ionic species and, optionally, solvent to initial configuration   //
    //   by Dr Andrey Brukhno - 2020-2023, Daresbury Laboratory, SCD, STFC, UKRI  //
    //                                                                            //
    ////////////////////////////////////////////////////////////////////////////////
    
    
    
    Adding solvent from template 'spc216.gro' : 'DOPC2148-ETOH132.gro' -> 'DOPC2148-ETOH132-wspce.gro'
    :-) GROMACS - gmx solvate, 2025.3 (-:
    
    Executable:   /usr/local/gromacs-2025.3/bin/gmx
    Data prefix:  /usr/local/gromacs-2025.3
    Working dir:  /home/avb7119/PycharmProjects/examples-new/GMX_DOPC_ETOH
    Command line:
    gmx solvate -cp DOPC2148-ETOH132.gro -cs spc216.gro -o DOPC2148-ETOH132-wspce.gro
    
    Reading solute configuration
    Reading solvent configuration
    
    Initialising inter-atomic distances...
    
    WARNING: Masses and atomic (Van der Waals) radii will be guessed
    based on residue and atom names, since they could not be
    definitively assigned from the information in your input
    files. These guessed numbers might deviate from the mass
    and radius of the atom type. Please check the output
    files if necessary. Note, that this functionality may
    be removed in a future GROMACS version. Please, consider
    using another file format for your input.
    
    NOTE: From version 5.0 gmx solvate uses the Van der Waals radii
    from the source below. This means the results may be different
    compared to previous GROMACS versions.
    
    ++++ PLEASE READ AND CITE THE FOLLOWING REFERENCE ++++
    A. Bondi
    van der Waals Volumes and Radii
    J. Phys. Chem. (1964)
    DOI: 10.1021/j100785a001
    -------- -------- --- Thank You --- -------- --------
    
    Generating solvent configuration
    Will generate new solvent configuration of 15x15x15 boxes
    Solvent box contains 1927293 atoms in 642431 residues
    Removed 102045 solvent atoms due to solvent-solvent overlap
    Removed 292947 solvent atoms due to solute-solvent overlap
    Sorting configuration
    Found 1 molecule type:
    SOL (   3 atoms): 510767 residues
    Generated solvent containing 1532301 atoms in 510767 residues
    Writing generated configuration to DOPC2148-ETOH132-wspce.gro
    
    Output configuration contains 1829913 atoms in 513047 residues
    Volume                 :       18555 (nm^3)
    Density                :     975.334 (g/l)
    Number of solvent molecules:  510767
    
    
    GROMACS reminds you: "Enthusiasm is the mother of effort, and without it nothing great was ever achieved." (Ralph Waldo Emerson)
    
    renamed 'DOPC2148-ETOH132-wspce.gro' -> 'DOPC2148-ETOH132-wTIP3.gro'
    renamed 'DOPC2148-ETOH132-wTIP3.gro-bak' -> 'DOPC2148-ETOH132-wspce.gro'
    
    
    
    Command 'gmx-add-ions-solv.bsh DOPC2148-ETOH132 0 ./toppar/single-ions.gro SOLV' terminated with code 0
    
    Number of atoms in file 'DOPC2148-ETOH132-wTIP3.gro ' = 1829913
    Number of atoms in solutes = 138 * 2148 + 9 * 132 = 297612
    Number of ions added = 0
    
    renamed 'template.top' -> 'DOPC2148-ETOH132-wTIP3.top'
    
    
    gmx-setup-multi.bsh : ALL DONE!
    
    
    Command 'gmx-setup-multi.bsh config_DOPC-ETOH_mi0-8_mx84-0_frc95x5_ves_nmf2280-745-1535_cr50-85A_dm5.66-6.7A_sb30A.gro DOPC,ETOH 138,9' terminated with code 0
    config_DOPC-ETOH_mi0-8_mx84-0_frc95x5_ves_nmf2280-745-1535_cr50-85A_dm5.66-6.7A_sb30A.gro
    DOPC2148-ETOH132.gro
    DOPC2148-ETOH132-wspce.gro
    DOPC2148-ETOH132-wTIP3.gro


In the output check the number of solvent (water) molecules added:

.. code:: text

   Output configuration contains 1829913 atoms in 513047 residues
   Volume                 :       18555 (nm^3)
   Density                :     975.334 (g/l)
   Number of solvent molecules:  510767

Check the files generated up to now:

.. code:: ipython3

    # check the new files:
    !ls DOPC*


.. code:: text

    DOPC2148-ETOH132.gro	    DOPC2148-ETOH132-wTIP3.gro
    DOPC2148-ETOH132-wspce.gro  DOPC2148-ETOH132-wTIP3.top


**Note:** All the files ``DOPC2148-ETOH132*`` correspond to the system
where ethanol is only present in between the bilayer leaflets.

You can store them away in a separate folder, say ``init0``:

.. code:: ipython3

    !mkdir init0
    !mv DOPC2148-ETOH132-* init0
    !ls DOPC*


.. code:: text

    DOPC2148-ETOH132.gro


Now, using ``DOPC2148-ETOH132.gro`` as input, we will randomly insert
additional 510 molecules of ethanol, making it’s number fraction in the
solution close to 10 %. Note how we use option ``-rot xyz`` to also
randomly rotate ethanol molecules before inserting them.

.. code:: ipython3

    !gmx insert-molecules -f DOPC2148-ETOH132.gro -ci toppar/ETOH.gro -o DOPC2148-ETOH642.gro -nmol 510 -rot xyz


.. code:: text

                     :-) GROMACS - gmx insert-molecules, 2025.3 (-:
    
    Executable:   /usr/local/gromacs-2025.3/bin/gmx
    Data prefix:  /usr/local/gromacs-2025.3
    Working dir:  /home/avb7119/PycharmProjects/examples-new/GMX_DOPC_ETOH
    Command line:
      gmx insert-molecules -f DOPC2148-ETOH132.gro -ci toppar/ETOH.gro -o DOPC2148-ETOH642.gro -nmol 510 -rot xyz
    
    Reading solute configuration
    Initialising inter-atomic distances...
    
    WARNING: Masses and atomic (Van der Waals) radii will be guessed
             based on residue and atom names, since they could not be
             definitively assigned from the information in your input
             files. These guessed numbers might deviate from the mass
             and radius of the atom type. Please check the output
             files if necessary. Note, that this functionality may
             be removed in a future GROMACS version. Please, consider
             using another file format for your input.
    
    NOTE: From version 5.0 gmx insert-molecules uses the Van der Waals radii
    from the source below. This means the results may be different
    compared to previous GROMACS versions.
    
    ++++ PLEASE READ AND CITE THE FOLLOWING REFERENCE ++++
    A. Bondi
    van der Waals Volumes and Radii
    J. Phys. Chem. (1964)
    DOI: 10.1021/j100785a001
    -------- -------- --- Thank You --- -------- --------
    
    Using random seed -42254858
    Try 1 success (now 297621 atoms)!
    Try 2 success (now 297630 atoms)!
    Try 3 success (now 297639 atoms)!
    Try 4 success (now 297648 atoms)!
    Try 5 success (now 297657 atoms)!
    Try 7 success (now 297666 atoms)!
    Try 9 success (now 297675 atoms)!
    Try 10 success (now 297684 atoms)!
    ...
    Try 670 success (now 302112 atoms)!
    Try 671 success (now 302121 atoms)!
    Try 673 success (now 302130 atoms)!
    Try 674 success (now 302139 atoms)!
    Try 675 success (now 302148 atoms)!
    Try 676 success (now 302157 atoms)!
    Try 677 success (now 302166 atoms)!
    Try 678 success (now 302175 atoms)!
    Try 679 success (now 302184 atoms)!
    Try 681 success (now 302193 atoms)!
    Try 683 success (now 302202 atoms)!
    
    Added 510 molecules (out of 510 requested)
    Writing generated configuration to DOPC2148-ETOH642.gro
    
    Output configuration contains 302202 atoms in 2790 residues
    
    GROMACS reminds you: "Sir, spare your threats: The bug which you would fright me with I seek." (Hermione, Act III, scene II of Shakespeare's Winter's Tale)
    


Here is the relevant output (scroll down the above cell to see it):

::

   Added 510 molecules (out of 510 requested)
   Writing generated configuration to DOPC2148-ETOH642.gro

Check the files generated up to now:

.. code:: ipython3

    # check the new files:
    !ls DOPC*


.. code:: text

    DOPC2148-ETOH132.gro  DOPC2148-ETOH642.gro


The newly created configuration file ``DOPC2148-ETOH642.gro`` contains
all the ethanol molecules we need, inside and outside the bilayer!

3 & 4 Adding ionic species (if any) and water
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Now we can finally add ions (if any) and water by running
**gmx-setup-multi** again. For the purposes of this tutorial we won’t
insert any ions as the lipid is zwitterionic (i.e. electroneutral
overall).

.. code:: ipython3

    !gmx-setup-multi DOPC2148-ETOH642.gro DOPC,ETOH 138,9


.. code:: text

    
    ////////////////////////////////////////////////////////////////////////////////
    //                                                                            //
    //   Workflow for creating Gromacs inputs for complex multicomponent systems //
    //   by Dr Andrey Brukhno - 2020-2024, Daresbury Laboratory, SCD, STFC, UKRI  //
    //                                                                            //
    ////////////////////////////////////////////////////////////////////////////////
    
    
    Requested solute name(s): [DOPC ETOH] # 2
    Solute(s) atom number(s): [138 9] # 2
    Initially species C-ions: # 0 - [] # ( 0 )
    Species C-ions: # 0 - [] # ( 0 )
    
    Now creating topology template based on the parameters given ...
    
    Found molecule number(s): [2148 642] <-> [DOPC ETOH]
    Counter-ions to be added: [] <-> []
    Salt pairs to be added:   0 [NAT CLA]
    
    
    Summary of added ions: [] <- []:[]
    
    The solute will be solvated with 'TIP3' water model - standard in CHARMM FF.
    The task-name 'DOPC2148-ETOH642-wTIP3' will be used - more actions to follow.
    
    Template topology file has been generated!
    
    cp: 'DOPC2148-ETOH642.gro' and 'DOPC2148-ETOH642.gro' are the same file
    
    Now working on configuration file DOPC2148-ETOH642.gro ...
    
    ////////////////////////////////////////////////////////////////////////////////
    //                                                                            //
    //   Workflow for creating Gromacs inputs for a one-component solute system   //
    //   Adding ionic species and, optionally, solvent to initial configuration   //
    //   by Dr Andrey Brukhno - 2020-2023, Daresbury Laboratory, SCD, STFC, UKRI  //
    //                                                                            //
    ////////////////////////////////////////////////////////////////////////////////
    
    
    
    Adding solvent from template 'spc216.gro' : 'DOPC2148-ETOH642.gro' -> 'DOPC2148-ETOH642-wspce.gro'
    :-) GROMACS - gmx solvate, 2025.3 (-:
    
    Executable:   /usr/local/gromacs-2025.3/bin/gmx
    Data prefix:  /usr/local/gromacs-2025.3
    Working dir:  /home/avb7119/PycharmProjects/examples-new/GMX_DOPC_ETOH
    Command line:
    gmx solvate -cp DOPC2148-ETOH642.gro -cs spc216.gro -o DOPC2148-ETOH642-wspce.gro
    
    Reading solute configuration
    Reading solvent configuration
    
    Initialising inter-atomic distances...
    
    WARNING: Masses and atomic (Van der Waals) radii will be guessed
    based on residue and atom names, since they could not be
    definitively assigned from the information in your input
    files. These guessed numbers might deviate from the mass
    and radius of the atom type. Please check the output
    files if necessary. Note, that this functionality may
    be removed in a future GROMACS version. Please, consider
    using another file format for your input.
    
    NOTE: From version 5.0 gmx solvate uses the Van der Waals radii
    from the source below. This means the results may be different
    compared to previous GROMACS versions.
    
    ++++ PLEASE READ AND CITE THE FOLLOWING REFERENCE ++++
    A. Bondi
    van der Waals Volumes and Radii
    J. Phys. Chem. (1964)
    DOI: 10.1021/j100785a001
    -------- -------- --- Thank You --- -------- --------
    
    Generating solvent configuration
    Will generate new solvent configuration of 15x15x15 boxes
    Solvent box contains 1927293 atoms in 642431 residues
    Removed 102045 solvent atoms due to solvent-solvent overlap
    Removed 298416 solvent atoms due to solute-solvent overlap
    Sorting configuration
    Found 1 molecule type:
    SOL (   3 atoms): 508944 residues
    Generated solvent containing 1526832 atoms in 508944 residues
    Writing generated configuration to DOPC2148-ETOH642-wspce.gro
    
    Output configuration contains 1829034 atoms in 511734 residues
    Volume                 :       18555 (nm^3)
    Density                :     974.498 (g/l)
    Number of solvent molecules:  508944
    
    
    GROMACS reminds you: "I have a hunch that the unknown sequences of DNA will decode into copyright notices and patent protections." (Donald Knuth)
    
    renamed 'DOPC2148-ETOH642-wspce.gro' -> 'DOPC2148-ETOH642-wTIP3.gro'
    renamed 'DOPC2148-ETOH642-wTIP3.gro-bak' -> 'DOPC2148-ETOH642-wspce.gro'
    
    
    
    Command 'gmx-add-ions-solv.bsh DOPC2148-ETOH642 0 ./toppar/single-ions.gro SOLV' terminated with code 0
    
    Number of atoms in file 'DOPC2148-ETOH642-wTIP3.gro ' = 1829034
    Number of atoms in solutes = 138 * 2148 + 9 * 642 = 302202
    Number of ions added = 0
    
    renamed 'template.top' -> 'DOPC2148-ETOH642-wTIP3.top'
    
    
    gmx-setup-multi.bsh : ALL DONE!
    
    
    
    Command 'gmx-setup-multi.bsh DOPC2148-ETOH642.gro DOPC,ETOH 138,9' terminated with code 0


As a result, we got all the files we need to start an equilibration
simulation:

.. code:: ipython3

    # check the new files:
    !ls DOPC*


.. code:: text

    DOPC2148-ETOH132.gro  DOPC2148-ETOH642-wspce.gro  DOPC2148-ETOH642-wTIP3.top
    DOPC2148-ETOH642.gro  DOPC2148-ETOH642-wTIP3.gro


Running staged equilibration simulations
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Before starting the simulation, copy the .mdp files from ``toppar``:

.. code:: ipython3

    # check the new files:
    !cp toppar/D*mdp ./
    !ls *mdp


.. code:: text

    DOPC2148-ETOH642-wTIP3-eq0.mdp	DOPC2148-ETOH642-wTIP3-eq5.mdp
    DOPC2148-ETOH642-wTIP3-eq1.mdp	DOPC2148-ETOH642-wTIP3-eq6.mdp
    DOPC2148-ETOH642-wTIP3-eq2.mdp	DOPC2148-ETOH642-wTIP3-eq7.mdp
    DOPC2148-ETOH642-wTIP3-eq3.mdp	DOPC2148-ETOH642-wTIP3-eq8.mdp
    DOPC2148-ETOH642-wTIP3-eq4.mdp	DOPC2148-ETOH642-wTIP3-eq9.mdp


.. code:: ipython3

    # check the restraining force constants in (kJ/mol)/nm^2:
    !grep FC_LIP D*mdp


.. code:: text

    DOPC2148-ETOH642-wTIP3-eq0.mdp:;define                  = -DPOSRES -DPOSRES_FC_LIP=1000.0
    DOPC2148-ETOH642-wTIP3-eq1.mdp:define                  = -DPOSRES -DPOSRES_FC_LIP=300.0
    DOPC2148-ETOH642-wTIP3-eq2.mdp:define                  = -DPOSRES -DPOSRES_FC_LIP=200.0
    DOPC2148-ETOH642-wTIP3-eq3.mdp:define                  = -DPOSRES -DPOSRES_FC_LIP=100.0
    DOPC2148-ETOH642-wTIP3-eq4.mdp:define                  = -DPOSRES -DPOSRES_FC_LIP=50.0
    DOPC2148-ETOH642-wTIP3-eq5.mdp:define                  = -DPOSRES -DPOSRES_FC_LIP=20.0
    DOPC2148-ETOH642-wTIP3-eq6.mdp:;define                  = -DPOSRES -DPOSRES_FC_LIP=25
    DOPC2148-ETOH642-wTIP3-eq7.mdp:;define                  = -DPOSRES -DPOSRES_FC_LIP=25
    DOPC2148-ETOH642-wTIP3-eq8.mdp:;define                  = -DPOSRES -DPOSRES_FC_LIP=25
    DOPC2148-ETOH642-wTIP3-eq9.mdp:;define                  = -DPOSRES -DPOSRES_FC_LIP=25


.. code:: ipython3

    # check the new files:
    !cp toppar/D*mdp ./
    !ls *mdp


.. code:: text

    DOPC2148-ETOH642-wTIP3-eq0.mdp	DOPC2148-ETOH642-wTIP3-eq5.mdp
    DOPC2148-ETOH642-wTIP3-eq1.mdp	DOPC2148-ETOH642-wTIP3-eq6.mdp
    DOPC2148-ETOH642-wTIP3-eq2.mdp	DOPC2148-ETOH642-wTIP3-eq7.mdp
    DOPC2148-ETOH642-wTIP3-eq3.mdp	DOPC2148-ETOH642-wTIP3-eq8.mdp
    DOPC2148-ETOH642-wTIP3-eq4.mdp	DOPC2148-ETOH642-wTIP3-eq9.mdp


.. code:: ipython3

    # check the MD timestep (ps):
    !grep dt D*mdp


.. code:: text

    DOPC2148-ETOH642-wTIP3-eq1.mdp:dt                      = 0.001
    DOPC2148-ETOH642-wTIP3-eq2.mdp:dt                      = 0.001
    DOPC2148-ETOH642-wTIP3-eq3.mdp:dt                      = 0.001
    DOPC2148-ETOH642-wTIP3-eq4.mdp:dt                      = 0.002
    DOPC2148-ETOH642-wTIP3-eq5.mdp:dt                      = 0.002
    DOPC2148-ETOH642-wTIP3-eq6.mdp:dt                      = 0.002
    DOPC2148-ETOH642-wTIP3-eq7.mdp:dt                      = 0.002
    DOPC2148-ETOH642-wTIP3-eq8.mdp:dt                      = 0.002
    DOPC2148-ETOH642-wTIP3-eq9.mdp:dt                      = 0.002


.. code:: ipython3

    # check the simulation length (number of time steps):
    !grep nsteps D*mdp


.. code:: text

    DOPC2148-ETOH642-wTIP3-eq0.mdp:nsteps                  = 10000
    DOPC2148-ETOH642-wTIP3-eq1.mdp:nsteps                  = 50000
    DOPC2148-ETOH642-wTIP3-eq2.mdp:nsteps                  = 50000
    DOPC2148-ETOH642-wTIP3-eq3.mdp:nsteps                  = 100000
    DOPC2148-ETOH642-wTIP3-eq4.mdp:nsteps                  = 250000
    DOPC2148-ETOH642-wTIP3-eq5.mdp:nsteps                  = 500000
    DOPC2148-ETOH642-wTIP3-eq6.mdp:;nsteps                  = 5000000
    DOPC2148-ETOH642-wTIP3-eq6.mdp:nsteps                  = 2500000
    DOPC2148-ETOH642-wTIP3-eq7.mdp:;nsteps                  = 5000000
    DOPC2148-ETOH642-wTIP3-eq7.mdp:nsteps                  = 2500000
    DOPC2148-ETOH642-wTIP3-eq8.mdp:;nsteps                  = 5000000
    DOPC2148-ETOH642-wTIP3-eq8.mdp:nsteps                  = 2500000
    DOPC2148-ETOH642-wTIP3-eq9.mdp:;nsteps                  = 5000000
    DOPC2148-ETOH642-wTIP3-eq9.mdp:nsteps                  = 2500000


Now you can start the equilibration process.

.. note:: 
  For this relatively large system the simulation wallclock
  time can be a day or even longer, depending on the resources available.

.. code:: text

   $ gmx-equilibrate DPPC1-wTIP3 0 5 8

The latter command will run Gromacs on 8 CPU threads and iterate through
five stages (one energy minimization, one short NVT and three isotropic
NPT runs), after which the results will be stored in subdirs: ``eq0``,
``eq1``, ``eq2``, ``eq3``, ``eq4``, ``eq5``. Check the configuration and
trajectory files (``eq?/DPPC1-wTIP3-eq?.gro`` and
``eq?/DPPC1-wTIP3-eq?.xtc``) visually in VMD visualisation software to
visually judge about the progress of the vesicle relaxation and the
drift of ethanol molecules.

.. note:: 
  To keep the size of the tutorial archive manageable, we only
  provide the .gro files.

.. note:: 
  The stages ``eq1`` through ``eq5`` involve so-called
  flat-bottom restraints in order to maintain the overall shape of the
  vesicle during the relaxation process, whereas the restraining force
  constant is gradually reduced from stage to stage, as is evident from
  the above check on ``define  = -DPOSRES`` records in .mdp files.

