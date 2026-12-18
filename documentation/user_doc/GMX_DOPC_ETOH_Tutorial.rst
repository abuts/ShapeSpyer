Gromacs workflow with two component solvent: ethanol in water
=============================================================

If necessary, follow the Shapespyer installation instructions: `https://simnavi.gitlab.io/shapespyer.io/installation.html <https://simnavi.gitlab.io/shapespyer.io/installation.html>`__

Motivation
----------

.. image:: images/ETOH_smiles.png
   :alt: Ethanol

Ethanol is a versatile ``green`` solvent used in lipid sample preparation to dissolve, extract, and analyze lipids, particularly as an alternative to hazardous chlorinated solvents. It is also essential in lipid nanoparticle (LNP) formation, protein precipitation for lipidomics, and as a storage preservative. In lipid nanoparticle (LNP) formulation, ethanol acts as a solvent for lipid components in the **ethanol injection method**, facilitating the formation of liposomes and LNPs, typically by forming a 'core' with nucleic acids when mixed with water. It effectively dissolves lipids and aids in creating small, stable particles, although it can destabilize membrane structures if not removed promptly.

The **injection method** (adding water to the buffer with lipids in ethanol and nucleic acid) aims to remove ethanol from the solution completely. However, at the latest stages it is difficult to charge about the (trace) amounts of ethanol possibly still remaining in the aqueous solution or trapped in between the bilayer leaflets.

Therfore, it is important to be able to model lipid systems in an aqueous solution containing ethanol. This tutorial illustrates how to add small amounts of ethanol into the lipid vesicle structure and, then, to the solution too.

General workflow
----------------

1. Create a lipid vesicle structure with trace amounts of ethanol.

2. Add additional ethanol molecules into the simulation box to (later) mix with water.

3. Add ionic species if necessary.

4. Add water to the system to solvate the vesicle and fill in the box.

From other tutorials it is clear that normally one can combine and do steps 3 and 4 in one go, by using **gmx-setup-multi** tool which adds ionic species and then solvates the structure. So, the addition of a *cosolvent* like ethanol can be done straight after creating the initial structure (which can also contain some ethanol).

1. Creating DOPC lipid vesicles with 5% of ethanol near the mid-surface.
------------------------------------------------------------------------

Switch to ``shapespyer/examples/GMX_DOPC_ETOH``. The necessary input files are found in ``./inp``, whereas the topology (``*.itp``) files are located in ``./toppar``.

For input we will use a configuration file containing one DOPC and one ETOH molecule(s): ``inp/config_DOPC-ETOH.gro``. Run the following command to obtain a vesicle with inner radius of 5 nm.

.. code-block:: text

   > shape -v -i inp/config_DOPC-ETOH.gro -o config -x .gro -r [DOPC,ETOH] --mext [84,0] --mint [0,8] -s ves --fill=fibo --rmin [5.0,8.5] --nmols=[745,1535] --sbuf 3.0 --fracs=[95,5] > shape_DOPC-ETOH_ves_rev.log

   > ls config*
   config_DOPC-ETOH_mi0-8_mx84-0_frc95x5_ves_nmf2280-745-1535_cr50-85A_dm5.66-6.7A_sb30A.gro
   config_DOPC-ETOH_mi0-8_mx84-0_frc95x5_ves_nmf2280-745-1535_cr50-85A_dm5.66-6.7A_sb30A.gro.inp.yaml
   config_DOPC-ETOH_mi0-8_mx84-0_frc95x5_ves_nmf2280-745-1535_cr50-85A_dm5.66-6.7A_sb30A.gro.log
   config_DOPC-ETOH_mi0-8_mx84-0_frc95x5_ves_nmf2280-745-1535_cr50-85A_dm5.66-6.7A_sb30A.gro.yaml

.. code-block:: ipython3

   !shape -v -i inp/config_DOPC-ETOH.gro -o config -x .gro -r [DOPC,ETOH] --mext [84,0] --mint [0,8] -s ves --fill=fibo --rmin [5.0,8.5] --nmols=[745,1535] --sbuf 3.0 --fracs=[95,5] > shape_DOPC-ETOH_ves_rev.log
   !ls config*

.. code-block:: text

   config_DOPC-ETOH_mi0-8_mx84-0_frc95x5_ves_nmf2280-745-1535_cr50-85A_dm5.66-6.7A_sb30A.gro
   config_DOPC-ETOH_mi0-8_mx84-0_frc95x5_ves_nmf2280-745-1535_cr50-85A_dm5.66-6.7A_sb30A.gro.inp.yaml
   config_DOPC-ETOH_mi0-8_mx84-0_frc95x5_ves_nmf2280-745-1535_cr50-85A_dm5.66-6.7A_sb30A.gro.log
   config_DOPC-ETOH_mi0-8_mx84-0_frc95x5_ves_nmf2280-745-1535_cr50-85A_dm5.66-6.7A_sb30A.gro.yaml

In the above command we chose reasonable ``mint`` and ``mext`` indices for both compounds and specified number fractions of ``95:5 %``, correspondingly. The number of molecules ``nmols`` in the internal and external layers should correspond to a stable spheroid vesicle (after equilibration), and the solvation buffer ``--sbuf=3.0`` nm should be sufficient to ensure that the periodic images of the vesicle effectively do not interact with each other.

2. Inserting additional ethanol molecules to make solution with approximately 10% of ethanol.
---------------------------------------------------------------------------------------------

First, we need to estimate how many water molecules would be added *without* ethanol:

.. code-block:: text

   > gmx-setup-multi config_DOPC-ETOH_mi0-8_mx84-0_frc95x5_ves_nmf2280-745-1535_cr50-85A_dm5.66-6.7A_sb30A.gro DOPC,ETOH 138,9

.. code-block:: ipython3

   !gmx-setup-multi config_DOPC-ETOH_mi0-8_mx84-0_frc95x5_ves_nmf2280-745-1535_cr50-85A_dm5.66-6.7A_sb30A.gro DOPC,ETOH 138,9
   !ls *gro

.. code-block:: text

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
   Working dir:  /home/user/PycharmProjects/examples-new/GMX_DOPC_ETOH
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

.. code-block:: text

   Output configuration contains 1829913 atoms in 513047 residues
   Volume                 :       18555 (nm^3)
   Density                :     975.334 (g/l)
   Number of solvent molecules:  510767

Check the files generated up to now:

.. code-block:: text

   > ls *gro
   config_DOPC-ETOH_mi0-8_mx84-0_frc95x5_ves_nmf2280-745-1535_cr50-85A_dm5.66-6.7A_sb30A.gro
   DOPC2148-ETOH132.gro  DOPC2148-ETOH132-wspce.gro  DOPC2148-ETOH132-wTIP3.gro  DOPC2148-ETOH132-wTIP3.top

.. code-block:: ipython3

   # check the new files:
   !ls DOPC*

.. code-block:: text

   DOPC2148-ETOH132.gro	    DOPC2148-ETOH132-wTIP3.gro
   DOPC2148-ETOH132-wspce.gro  DOPC2148-ETOH132-wTIP3.top

**Note:** All the files ``DOPC2148-ETOH132*`` correspond to the system where ethanol is only present in between the bilayer leaflets.

You can store them away in a separate folder, say ``init0``:

.. code-block:: ipython3

   !mkdir init0
   !mv DOPC2148-ETOH132-* init0
   !ls DOPC*

.. code-block:: text

   DOPC2148-ETOH132.gro

Now, using ``DOPC2148-ETOH132.gro`` as input, we will randomly insert additional 510 molecules of ethanol, making it's number fraction in the solution close to 10 %. Note how we use option ``-rot xyz`` to also randomly rotate ethanol molecules before inserting them.

.. code-block:: text

   > gmx insert-molecules -f DOPC2148-ETOH132.gro -ci toppar/ETOH.gro -o DOPC2148-ETOH642.gro -nmol 510 -rot xyz

.. code-block:: ipython3

   !gmx insert-molecules -f DOPC2148-ETOH132.gro -ci toppar/ETOH.gro -o DOPC2148-ETOH642.gro -nmol 510 -rot xyz

.. code-block:: text

                    :-) GROMACS - gmx insert-molecules, 2025.3 (-:

   Executable:   /usr/local/gromacs-2025.3/bin/gmx
   Data prefix:  /usr/local/gromacs-2025.3
   Working dir:  /home/user/PycharmProjects/examples-new/GMX_DOPC_ETOH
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
   Try 12 success (now 297693 atoms)!
   Try 13 success (now 297702 atoms)!
   Try 14 success (now 297711 atoms)!
   Try 15 success (now 297720 atoms)!
   Try 16 success (now 297729 atoms)!
   Try 17 success (now 297738 atoms)!
   Try 18 success (now 297747 atoms)!
   Try 19 success (now 297756 atoms)!
   Try 21 success (now 297765 atoms)!
   Try 22 success (now 297774 atoms)!
   Try 23 success (now 297783 atoms)!
   Try 24 success (now 297792 atoms)!
   Try 25 success (now 297801 atoms)!
   Try 27 success (now 297810 atoms)!
   Try 28 success (now 297819 atoms)!
   Try 29 success (now 297828 atoms)!
   Try 31 success (now 297837 atoms)!
   Try 33 success (now 297846 atoms)!
   Try 34 success (now 297855 atoms)!
   Try 35 success (now 297864 atoms)!
   Try 36 success (now 297873 atoms)!
   Try 37 success (now 297882 atoms)!
   Try 38 success (now 297891 atoms)!
   Try 39 success (now 297900 atoms)!
   Try 41 success (now 297909 atoms)!
   Try 42 success (now 297918 atoms)!
   Try 43 success (now 297927 atoms)!
   Try 44 success (now 297936 atoms)!
   Try 46 success (now 297945 atoms)!
   Try 47 success (now 297954 atoms)!
   Try 48 success (now 297963 atoms)!
   Try 49 success (now 297972 atoms)!
   Try 51 success (now 297981 atoms)!
   Try 52 success (now 297990 atoms)!
   Try 53 success (now 297999 atoms)!
   Try 54 success (now 298008 atoms)!
   Try 55 success (now 298017 atoms)!
   Try 56 success (now 298026 atoms)!
   Try 57 success (now 298035 atoms)!
   Try 58 success (now 298044 atoms)!
   Try 59 success (now 298053 atoms)!
   Try 60 success (now 298062 atoms)!
   Try 61 success (now 298071 atoms)!
   Try 62 success (now 298080 atoms)!
   Try 63 success (now 298089 atoms)!
   Try 64 success (now 298098 atoms)!
   Try 67 success (now 298107 atoms)!
   Try 68 success (now 298116 atoms)!
   Try 69 success (now 298125 atoms)!
   Try 70 success (now 298134 atoms)!
   Try 71 success (now 298143 atoms)!
   Try 74 success (now 298152 atoms)!
   Try 75 success (now 298161 atoms)!
   Try 76 success (now 298170 atoms)!
   Try 77 success (now 298179 atoms)!
   Try 78 success (now 298188 atoms)!
   Try 79 success (now 298197 atoms)!
   Try 80 success (now 298206 atoms)!
   Try 81 success (now 298215 atoms)!
   Try 82 success (now 298224 atoms)!
   Try 83 success (now 298233 atoms)!
   Try 84 success (now 298242 atoms)!
   Try 85 success (now 298251 atoms)!
   Try 86 success (now 298260 atoms)!
   Try 87 success (now 298269 atoms)!
   Try 89 success (now 298278 atoms)!
   Try 90 success (now 298287 atoms)!
   Try 91 success (now 298296 atoms)!
   Try 92 success (now 298305 atoms)!
   Try 93 success (now 298314 atoms)!
   Try 94 success (now 298323 atoms)!
   Try 95 success (now 298332 atoms)!
   Try 96 success (now 298341 atoms)!
   Try 99 success (now 298350 atoms)!
   Try 100 success (now 298359 atoms)!
   Try 101 success (now 298368 atoms)!
   Try 103 success (now 298377 atoms)!
   Try 104 success (now 298386 atoms)!
   Try 105 success (now 298395 atoms)!
   Try 107 success (now 298404 atoms)!
   Try 109 success (now 298413 atoms)!
   Try 114 success (now 298422 atoms)!
   Try 116 success (now 298431 atoms)!
   Try 118 success (now 298440 atoms)!
   Try 119 success (now 298449 atoms)!
   Try 121 success (now 298458 atoms)!
   Try 122 success (now 298467 atoms)!
   Try 123 success (now 298476 atoms)!
   Try 124 success (now 298485 atoms)!
   Try 125 success (now 298494 atoms)!
   Try 126 success (now 298503 atoms)!
   Try 127 success (now 298512 atoms)!
   Try 128 success (now 298521 atoms)!
   Try 129 success (now 298530 atoms)!
   Try 131 success (now 298539 atoms)!
   Try 132 success (now 298548 atoms)!
   Try 133 success (now 298557 atoms)!
   Try 135 success (now 298566 atoms)!
   Try 137 success (now 298575 atoms)!
   Try 139 success (now 298584 atoms)!
   Try 140 success (now 298593 atoms)!
   Try 141 success (now 298602 atoms)!
   Try 143 success (now 298611 atoms)!
   Try 144 success (now 298620 atoms)!
   Try 146 success (now 298629 atoms)!
   Try 148 success (now 298638 atoms)!
   Try 151 success (now 298647 atoms)!
   Try 152 success (now 298656 atoms)!
   Try 153 success (now 298665 atoms)!
   Try 154 success (now 298674 atoms)!
   Try 155 success (now 298683 atoms)!
   Try 156 success (now 298692 atoms)!
   Try 158 success (now 298701 atoms)!
   Try 159 success (now 298710 atoms)!
   Try 161 success (now 298719 atoms)!
   Try 162 success (now 298728 atoms)!
   Try 166 success (now 298737 atoms)!
   Try 167 success (now 298746 atoms)!
   Try 168 success (now 298755 atoms)!
   Try 169 success (now 298764 atoms)!
   Try 170 success (now 298773 atoms)!
   Try 171 success (now 298782 atoms)!
   Try 172 success (now 298791 atoms)!
   Try 175 success (now 298800 atoms)!
   Try 176 success (now 298809 atoms)!
   Try 177 success (now 298818 atoms)!
   Try 178 success (now 298827 atoms)!
   Try 179 success (now 298836 atoms)!
   Try 180 success (now 298845 atoms)!
   Try 181 success (now 298854 atoms)!
   Try 182 success (now 298863 atoms)!
   Try 185 success (now 298872 atoms)!
   Try 187 success (now 298881 atoms)!
   Try 188 success (now 298890 atoms)!
   Try 189 success (now 298899 atoms)!
   Try 190 success (now 298908 atoms)!
   Try 191 success (now 298917 atoms)!
   Try 192 success (now 298926 atoms)!
   Try 193 success (now 298935 atoms)!
   Try 194 success (now 298944 atoms)!
   Try 196 success (now 298953 atoms)!
   Try 197 success (now 298962 atoms)!
   Try 199 success (now 298971 atoms)!
   Try 201 success (now 298980 atoms)!
   Try 202 success (now 298989 atoms)!
   Try 203 success (now 298998 atoms)!
   Try 204 success (now 299007 atoms)!
   Try 205 success (now 299016 atoms)!
   Try 206 success (now 299025 atoms)!
   Try 207 success (now 299034 atoms)!
   Try 209 success (now 299043 atoms)!
   Try 210 success (now 299052 atoms)!
   Try 212 success (now 299061 atoms)!
   Try 213 success (now 299070 atoms)!
   Try 214 success (now 299079 atoms)!
   Try 215 success (now 299088 atoms)!
   Try 216 success (now 299097 atoms)!
   Try 217 success (now 299106 atoms)!
   Try 218 success (now 299115 atoms)!
   Try 219 success (now 299124 atoms)!
   Try 220 success (now 299133 atoms)!
   Try 221 success (now 299142 atoms)!
   Try 222 success (now 299151 atoms)!
   Try 229 success (now 299160 atoms)!
   Try 230 success (now 299169 atoms)!
   Try 233 success (now 299178 atoms)!
   Try 235 success (now 299187 atoms)!
   Try 237 success (now 299196 atoms)!
   Try 238 success (now 299205 atoms)!
   Try 239 success (now 299214 atoms)!
   Try 240 success (now 299223 atoms)!
   Try 241 success (now 299232 atoms)!
   Try 242 success (now 299241 atoms)!
   Try 244 success (now 299250 atoms)!
   Try 245 success (now 299259 atoms)!
   Try 246 success (now 299268 atoms)!
   Try 248 success (now 299277 atoms)!
   Try 249 success (now 299286 atoms)!
   Try 250 success (now 299295 atoms)!
   Try 251 success (now 299304 atoms)!
   Try 253 success (now 299313 atoms)!
   Try 254 success (now 299322 atoms)!
   Try 255 success (now 299331 atoms)!
   Try 256 success (now 299340 atoms)!
   Try 257 success (now 299349 atoms)!
   Try 258 success (now 299358 atoms)!
   Try 259 success (now 299367 atoms)!
   Try 260 success (now 299376 atoms)!
   Try 261 success (now 299385 atoms)!
   Try 262 success (now 299394 atoms)!
   Try 263 success (now 299403 atoms)!
   Try 264 success (now 299412 atoms)!
   Try 265 success (now 299421 atoms)!
   Try 266 success (now 299430 atoms)!
   Try 267 success (now 299439 atoms)!
   Try 268 success (now 299448 atoms)!
   Try 269 success (now 299457 atoms)!
   Try 271 success (now 299466 atoms)!
   Try 272 success (now 299475 atoms)!
   Try 273 success (now 299484 atoms)!
   Try 274 success (now 299493 atoms)!
   Try 276 success (now 299502 atoms)!
   Try 278 success (now 299511 atoms)!
   Try 279 success (now 299520 atoms)!
   Try 280 success (now 299529 atoms)!
   Try 281 success (now 299538 atoms)!
   Try 283 success (now 299547 atoms)!
   Try 284 success (now 299556 atoms)!
   Try 285 success (now 299565 atoms)!
   Try 286 success (now 299574 atoms)!
   Try 287 success (now 299583 atoms)!
   Try 288 success (now 299592 atoms)!
   Try 289 success (now 299601 atoms)!
   Try 290 success (now 299610 atoms)!
   Try 291 success (now 299619 atoms)!
   Try 292 success (now 299628 atoms)!
   Try 293 success (now 299637 atoms)!
   Try 294 success (now 299646 atoms)!
   Try 295 success (now 299655 atoms)!
   Try 297 success (now 299664 atoms)!
   Try 300 success (now 299673 atoms)!
   Try 302 success (now 299682 atoms)!
   Try 304 success (now 299691 atoms)!
   Try 305 success (now 299700 atoms)!
   Try 307 success (now 299709 atoms)!
   Try 308 success (now 299718 atoms)!
   Try 309 success (now 299727 atoms)!
   Try 310 success (now 299736 atoms)!
   Try 311 success (now 299745 atoms)!
   Try 312 success (now 299754 atoms)!
   Try 313 success (now 299763 atoms)!
   Try 314 success (now 299772 atoms)!
   Try 315 success (now 299781 atoms)!
   Try 316 success (now 299790 atoms)!
   Try 317 success (now 299799 atoms)!
   Try 318 success (now 299808 atoms)!
   Try 319 success (now 299817 atoms)!
   Try 322 success (now 299826 atoms)!
   Try 323 success (now 299835 atoms)!
   Try 324 success (now 299844 atoms)!
   Try 325 success (now 299853 atoms)!
   Try 326 success (now 299862 atoms)!
   Try 327 success (now 299871 atoms)!
   Try 328 success (now 299880 atoms)!
   Try 329 success (now 299889 atoms)!
   Try 330 success (now 299898 atoms)!
   Try 331 success (now 299907 atoms)!
   Try 332 success (now 299916 atoms)!
   Try 333 success (now 299925 atoms)!
   Try 334 success (now 299934 atoms)!
   Try 336 success (now 299943 atoms)!
   Try 337 success (now 299952 atoms)!
   Try 338 success (now 299961 atoms)!
   Try 339 success (now 299970 atoms)!
   Try 340 success (now 299979 atoms)!
   Try 341 success (now 299988 atoms)!
   Try 342 success (now 299997 atoms)!
   Try 344 success (now 300006 atoms)!
   Try 345 success (now 300015 atoms)!
   Try 346 success (now 300024 atoms)!
   Try 347 success (now 300033 atoms)!
   Try 348 success (now 300042 atoms)!
   Try 349 success (now 300051 atoms)!
   Try 350 success (now 300060 atoms)!
   Try 352 success (now 300069 atoms)!
   Try 353 success (now 300078 atoms)!
   Try 354 success (now 300087 atoms)!
   Try 355 success (now 300096 atoms)!
   Try 359 success (now 300105 atoms)!
   Try 360 success (now 300114 atoms)!
   Try 361 success (now 300123 atoms)!
   Try 363 success (now 300132 atoms)!
   Try 364 success (now 300141 atoms)!
   Try 365 success (now 300150 atoms)!
   Try 366 success (now 300159 atoms)!
   Try 368 success (now 300168 atoms)!
   Try 369 success (now 300177 atoms)!
   Try 370 success (now 300186 atoms)!
   Try 371 success (now 300195 atoms)!
   Try 372 success (now 300204 atoms)!
   Try 373 success (now 300213 atoms)!
   Try 374 success (now 300222 atoms)!
   Try 376 success (now 300231 atoms)!
   Try 377 success (now 300240 atoms)!
   Try 378 success (now 300249 atoms)!
   Try 379 success (now 300258 atoms)!
   Try 380 success (now 300267 atoms)!
   Try 382 success (now 300276 atoms)!
   Try 383 success (now 300285 atoms)!
   Try 385 success (now 300294 atoms)!
   Try 386 success (now 300303 atoms)!
   Try 388 success (now 300312 atoms)!
   Try 390 success (now 300321 atoms)!
   Try 392 success (now 300330 atoms)!
   Try 394 success (now 300339 atoms)!
   Try 396 success (now 300348 atoms)!
   Try 397 success (now 300357 atoms)!
   Try 398 success (now 300366 atoms)!
   Try 399 success (now 300375 atoms)!
   Try 401 success (now 300384 atoms)!
   Try 403 success (now 300393 atoms)!
   Try 404 success (now 300402 atoms)!
   Try 405 success (now 300411 atoms)!
   Try 406 success (now 300420 atoms)!
   Try 407 success (now 300429 atoms)!
   Try 408 success (now 300438 atoms)!
   Try 409 success (now 300447 atoms)!
   Try 412 success (now 300456 atoms)!
   Try 413 success (now 300465 atoms)!
   Try 414 success (now 300474 atoms)!
   Try 415 success (now 300483 atoms)!
   Try 416 success (now 300492 atoms)!
   Try 417 success (now 300501 atoms)!
   Try 420 success (now 300510 atoms)!
   Try 422 success (now 300519 atoms)!
   Try 423 success (now 300528 atoms)!
   Try 424 success (now 300537 atoms)!
   Try 425 success (now 300546 atoms)!
   Try 426 success (now 300555 atoms)!
   Try 427 success (now 300564 atoms)!
   Try 428 success (now 300573 atoms)!
   Try 429 success (now 300582 atoms)!
   Try 430 success (now 300591 atoms)!
   Try 431 success (now 300600 atoms)!
   Try 432 success (now 300609 atoms)!
   Try 433 success (now 300618 atoms)!
   Try 435 success (now 300627 atoms)!
   Try 436 success (now 300636 atoms)!
   Try 437 success (now 300645 atoms)!
   Try 439 success (now 300654 atoms)!
   Try 440 success (now 300663 atoms)!
   Try 441 success (now 300672 atoms)!
   Try 442 success (now 300681 atoms)!
   Try 443 success (now 300690 atoms)!
   Try 444 success (now 300699 atoms)!
   Try 445 success (now 300708 atoms)!
   Try 447 success (now 300717 atoms)!
   Try 449 success (now 300726 atoms)!
   Try 450 success (now 300735 atoms)!
   Try 451 success (now 300744 atoms)!
   Try 452 success (now 300753 atoms)!
   Try 453 success (now 300762 atoms)!
   Try 454 success (now 300771 atoms)!
   Try 456 success (now 300780 atoms)!
   Try 458 success (now 300789 atoms)!
   Try 459 success (now 300798 atoms)!
   Try 460 success (now 300807 atoms)!
   Try 461 success (now 300816 atoms)!
   Try 463 success (now 300825 atoms)!
   Try 465 success (now 300834 atoms)!
   Try 467 success (now 300843 atoms)!
   Try 468 success (now 300852 atoms)!
   Try 470 success (now 300861 atoms)!
   Try 471 success (now 300870 atoms)!
   Try 473 success (now 300879 atoms)!
   Try 474 success (now 300888 atoms)!
   Try 475 success (now 300897 atoms)!
   Try 477 success (now 300906 atoms)!
   Try 479 success (now 300915 atoms)!
   Try 481 success (now 300924 atoms)!
   Try 482 success (now 300933 atoms)!
   Try 485 success (now 300942 atoms)!
   Try 487 success (now 300951 atoms)!
   Try 488 success (now 300960 atoms)!
   Try 491 success (now 300969 atoms)!
   Try 493 success (now 300978 atoms)!
   Try 496 success (now 300987 atoms)!
   Try 498 success (now 300996 atoms)!
   Try 499 success (now 301005 atoms)!
   Try 501 success (now 301014 atoms)!
   Try 502 success (now 301023 atoms)!
   Try 503 success (now 301032 atoms)!
   Try 505 success (now 301041 atoms)!
   Try 508 success (now 301050 atoms)!
   Try 509 success (now 301059 atoms)!
   Try 510 success (now 301068 atoms)!
   Try 511 success (now 301077 atoms)!
   Try 513 success (now 301086 atoms)!
   Try 514 success (now 301095 atoms)!
   Try 515 success (now 301104 atoms)!
   Try 516 success (now 301113 atoms)!
   Try 517 success (now 301122 atoms)!
   Try 518 success (now 301131 atoms)!
   Try 520 success (now 301140 atoms)!
   Try 521 success (now 301149 atoms)!
   Try 522 success (now 301158 atoms)!
   Try 524 success (now 301167 atoms)!
   Try 525 success (now 301176 atoms)!
   Try 526 success (now 301185 atoms)!
   Try 527 success (now 301194 atoms)!
   Try 528 success (now 301203 atoms)!
   Try 529 success (now 301212 atoms)!
   Try 531 success (now 301221 atoms)!
   Try 532 success (now 301230 atoms)!
   Try 533 success (now 301239 atoms)!
   Try 537 success (now 301248 atoms)!
   Try 539 success (now 301257 atoms)!
   Try 540 success (now 301266 atoms)!
   Try 541 success (now 301275 atoms)!
   Try 542 success (now 301284 atoms)!
   Try 544 success (now 301293 atoms)!
   Try 545 success (now 301302 atoms)!
   Try 546 success (now 301311 atoms)!
   Try 548 success (now 301320 atoms)!
   Try 549 success (now 301329 atoms)!
   Try 550 success (now 301338 atoms)!
   Try 551 success (now 301347 atoms)!
   Try 553 success (now 301356 atoms)!
   Try 554 success (now 301365 atoms)!
   Try 555 success (now 301374 atoms)!
   Try 556 success (now 301383 atoms)!
   Try 557 success (now 301392 atoms)!
   Try 558 success (now 301401 atoms)!
   Try 559 success (now 301410 atoms)!
   Try 560 success (now 301419 atoms)!
   Try 561 success (now 301428 atoms)!
   Try 562 success (now 301437 atoms)!
   Try 565 success (now 301446 atoms)!
   Try 570 success (now 301455 atoms)!
   Try 572 success (now 301464 atoms)!
   Try 573 success (now 301473 atoms)!
   Try 574 success (now 301482 atoms)!
   Try 575 success (now 301491 atoms)!
   Try 576 success (now 301500 atoms)!
   Try 577 success (now 301509 atoms)!
   Try 578 success (now 301518 atoms)!
   Try 580 success (now 301527 atoms)!
   Try 581 success (now 301536 atoms)!
   Try 582 success (now 301545 atoms)!
   Try 583 success (now 301554 atoms)!
   Try 586 success (now 301563 atoms)!
   Try 588 success (now 301572 atoms)!
   Try 589 success (now 301581 atoms)!
   Try 591 success (now 301590 atoms)!
   Try 594 success (now 301599 atoms)!
   Try 596 success (now 301608 atoms)!
   Try 597 success (now 301617 atoms)!
   Try 598 success (now 301626 atoms)!
   Try 599 success (now 301635 atoms)!
   Try 600 success (now 301644 atoms)!
   Try 601 success (now 301653 atoms)!
   Try 602 success (now 301662 atoms)!
   Try 603 success (now 301671 atoms)!
   Try 604 success (now 301680 atoms)!
   Try 605 success (now 301689 atoms)!
   Try 607 success (now 301698 atoms)!
   Try 609 success (now 301707 atoms)!
   Try 610 success (now 301716 atoms)!
   Try 611 success (now 301725 atoms)!
   Try 612 success (now 301734 atoms)!
   Try 613 success (now 301743 atoms)!
   Try 617 success (now 301752 atoms)!
   Try 618 success (now 301761 atoms)!
   Try 620 success (now 301770 atoms)!
   Try 621 success (now 301779 atoms)!
   Try 623 success (now 301788 atoms)!
   Try 625 success (now 301797 atoms)!
   Try 627 success (now 301806 atoms)!
   Try 628 success (now 301815 atoms)!
   Try 629 success (now 301824 atoms)!
   Try 630 success (now 301833 atoms)!
   Try 631 success (now 301842 atoms)!
   Try 633 success (now 301851 atoms)!
   Try 634 success (now 301860 atoms)!
   Try 635 success (now 301869 atoms)!
   Try 636 success (now 301878 atoms)!
   Try 637 success (now 301887 atoms)!
   Try 638 success (now 301896 atoms)!
   Try 640 success (now 301905 atoms)!
   Try 641 success (now 301914 atoms)!
   Try 642 success (now 301923 atoms)!
   Try 644 success (now 301932 atoms)!
   Try 646 success (now 301941 atoms)!
   Try 647 success (now 301950 atoms)!
   Try 648 success (now 301959 atoms)!
   Try 649 success (now 301968 atoms)!
   Try 651 success (now 301977 atoms)!
   Try 652 success (now 301986 atoms)!
   Try 653 success (now 301995 atoms)!
   Try 654 success (now 302004 atoms)!
   Try 656 success (now 302013 atoms)!
   Try 657 success (now 302022 atoms)!
   Try 659 success (now 302031 atoms)!
   Try 661 success (now 302040 atoms)!
   Try 662 success (now 302049 atoms)!
   Try 663 success (now 302058 atoms)!
   Try 664 success (now 302067 atoms)!
   Try 666 success (now 302076 atoms)!
   Try 667 success (now 302085 atoms)!
   Try 668 success (now 302094 atoms)!
   Try 669 success (now 302103 atoms)!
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

.. code-block:: text

   Added 510 molecules (out of 510 requested)
   Writing generated configuration to DOPC2148-ETOH642.gro

Check the files generated up to now:

.. code-block:: text

   > ls DOPC*
   DOPC2148-ETOH132.gro  DOPC2148-ETOH642.gro

.. code-block:: ipython3

   # check the new files:
   !ls DOPC*

.. code-block:: text

   DOPC2148-ETOH132.gro  DOPC2148-ETOH642.gro

The newly created configuration file ``DOPC2148-ETOH642.gro`` contains all the ethanol molecules we need, inside and outside the bilayer!

3 & 4 Adding ionic species (if any) and water
---------------------------------------------

Now we can finally add ions (if any) and water by running **gmx-setup-multi** again. For the purposes of this tutorial we won't insert any ions as the lipid is zwitterionic (i.e. electroneutral overall).

.. code-block:: text

   > gmx-setup-multi DOPC2148-ETOH642.gro DOPC,ETOH 138,9

.. code-block:: ipython3

   !gmx-setup-multi DOPC2148-ETOH642.gro DOPC,ETOH 138,9

.. code-block:: text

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
   Working dir:  /home/user/PycharmProjects/examples-new/GMX_DOPC_ETOH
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

As a result, we got all the files we need to start an equilibration simulation:

.. code-block:: text

   > ls
   DOPC2148-ETOH132.gro  DOPC2148-ETOH642-wspce.gro  DOPC2148-ETOH642-wTIP3.top
   DOPC2148-ETOH642.gro  DOPC2148-ETOH642-wTIP3.gro

.. code-block:: ipython3

   # check the new files:
   !ls DOPC*

.. code-block:: text

   DOPC2148-ETOH132.gro  DOPC2148-ETOH642-wspce.gro  DOPC2148-ETOH642-wTIP3.top
   DOPC2148-ETOH642.gro  DOPC2148-ETOH642-wTIP3.gro

Running staged equilibration simulations
----------------------------------------

Before starting the simulation, copy the .mdp files from ``toppar``:

.. code-block:: ipython3

   # check the new files:
   !cp toppar/D*mdp ./
   !ls *mdp

.. code-block:: text

   DOPC2148-ETOH642-wTIP3-eq0.mdp	DOPC2148-ETOH642-wTIP3-eq5.mdp
   DOPC2148-ETOH642-wTIP3-eq1.mdp	DOPC2148-ETOH642-wTIP3-eq6.mdp
   DOPC2148-ETOH642-wTIP3-eq2.mdp	DOPC2148-ETOH642-wTIP3-eq7.mdp
   DOPC2148-ETOH642-wTIP3-eq3.mdp	DOPC2148-ETOH642-wTIP3-eq8.mdp
   DOPC2148-ETOH642-wTIP3-eq4.mdp	DOPC2148-ETOH642-wTIP3-eq9.mdp

.. code-block:: ipython3

   # check the restraining force constants in (kJ/mol)/nm^2:
   !grep FC_LIP D*mdp

.. code-block:: text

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

.. code-block:: ipython3

   # check the new files:
   !cp toppar/D*mdp ./
   !ls *mdp

.. code-block:: text

   DOPC2148-ETOH642-wTIP3-eq0.mdp	DOPC2148-ETOH642-wTIP3-eq5.mdp
   DOPC2148-ETOH642-wTIP3-eq1.mdp	DOPC2148-ETOH642-wTIP3-eq6.mdp
   DOPC2148-ETOH642-wTIP3-eq2.mdp	DOPC2148-ETOH642-wTIP3-eq7.mdp
   DOPC2148-ETOH642-wTIP3-eq3.mdp	DOPC2148-ETOH642-wTIP3-eq8.mdp
   DOPC2148-ETOH642-wTIP3-eq4.mdp	DOPC2148-ETOH642-wTIP3-eq9.mdp

.. code-block:: ipython3

   # check the MD timestep (ps):
   !grep dt D*mdp

.. code-block:: text

   DOPC2148-ETOH642-wTIP3-eq1.mdp:dt                      = 0.001
   DOPC2148-ETOH642-wTIP3-eq2.mdp:dt                      = 0.001
   DOPC2148-ETOH642-wTIP3-eq3.mdp:dt                      = 0.001
   DOPC2148-ETOH642-wTIP3-eq4.mdp:dt                      = 0.002
   DOPC2148-ETOH642-wTIP3-eq5.mdp:dt                      = 0.002
   DOPC2148-ETOH642-wTIP3-eq6.mdp:dt                      = 0.002
   DOPC2148-ETOH642-wTIP3-eq7.mdp:dt                      = 0.002
   DOPC2148-ETOH642-wTIP3-eq8.mdp:dt                      = 0.002
   DOPC2148-ETOH642-wTIP3-eq9.mdp:dt                      = 0.002

.. code-block:: ipython3

   # check the simulation length (number of time steps):
   !grep nsteps D*mdp

.. code-block:: text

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

**NOTE** For this relatively large system the simulation (wallclock) time can be a day or even longer, depending on the resources available.

.. code-block:: text

   > gmx-equilibrate DPPC1-wTIP3 0 5 8

The latter command will run Gromacs on 8 CPU threads and iterate through five stages (one energy minimization, one short NVT and three isotropic NPT runs), after which the results will be stored in subdirs: ``eq0``, ``eq1``, ``eq2``, ``eq3``, ``eq4``, ``eq5``. Check the configuration and trajectory files (``eq?/DPPC1-wTIP3-eq?.gro`` and ``eq?/DPPC1-wTIP3-eq?.xtc``) visually in VMD visualisation softwae to visually judge about the progress of the vesicle relaxation and the drift of ethanol molecules.

**NOTE** To keep the size of the tutorial archive manageable, we only provide the .gro files.

**NOTE** The stages ``eq1`` through ``eq5`` involve so-called flat-bottom restraints in order to maintain the overall shape of the vesicle during the relaxation process, whereas the restraining force constant is gradually reduced from stage to stage, as is evident from the above check on ``define = -DPOSRES`` records in .mdp files.
