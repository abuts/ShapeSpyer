**TO DO list**
==============

0. Unify the code style and benchmarks [ALL]:
---------------------------------------------

0.1 Coding recommendations (to be followed!):
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 - Preferably, use PyCharm IDE (community or educational edition) - helps a lot!
 - CamelNames for Classes, camelNames for functions/methods & variables (where meaningful)
 - Hint on method/function return data type(s), same for the interface arguments
 - One empty line between functions/methods & groups of interrelated imports
 - Two empty lines between Classes & after all the imports done
 - Classes and methods/functions must finish with a closing comment: '# end of <its name>'
 - Meaningful DocStrings right after the definition (def) of Class/method/function/module
 - Comments must be meaningful and start with '# ' (hash symbol followed by a space)
 - Insightful, especially lengthy, comments must be prefixed by develoer's initials as follows:
 # AB: This is an insightful comment describing a crucial or difficult to follow piece of code

0.2 Testing and benchmarking (CI/CD):
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 - Unit-tests to be produced from every single case-study included in 'examples' subdirectory
 - Purified (=simplified) versions of these are to be included in 'bench' subdirectory [ALL]
 - Make benchmarks (=unit-tests) part of the CI/CD merging workflow in the repo on GitLab [AB]

1. Introduce topology features in Molecule class [AB - deadline?]:
------------------------------------------------------------------
 - bonds, angles, dihedrals (torsion angles)
 - make sure these are unified between Smiles and Molecule classes
 - methods for altering these, based on Crankshaft/Pivot Monte Carlo (MC)
 - method for a molecule rotation MC move
 - method for a molecule translation MC move
 - methods for regrowth and reptation MC moves?
 - try to make all the above consistent and compatible with MDverse / MDAnalysis package

2. Introduce a module / class for coarse-graining [AB,MS - deadline?]:
----------------------------------------------------------------------
 - use YAML or Jason formatted input file(s)
 - see if XML input could also be supported (for compatibility with DL_CGMAP and VOTCA packages)
 - provide compatibility with DPD models (DL_MESO package)

3. Introduce module(s) / classe(s) for force-fields [AB,MD,CY - deadline?]:
---------------------------------------------------------------------------
 - create Python API ports (wrapper functions/methods?) to MoSDeF package(s) -> OPLS-AA
 - general force-field generation via calling DL_FIELD (a black-box for now) -> Amber/CHARMM/OPLS

4. Introduce API porting from/to SasView (SAScalc) [AB - deadline?]:
--------------------------------------------------------------------
 - remains to see what needs to be done (work with JD & TS) ...

5. Provide support for DPD (DL_MESO) workflows [MS - deadline?]:
----------------------------------------------------------------
 - start with scripts for a basic workflow, similar to existing bash-scripts (gmx-*.bsh)
 - MS to decide ...

6. Provide support for MC (DL_MONTE) workflows [AB - deadline?]:
----------------------------------------------------------------
 - link with DLMONTE_Python package via APIs etc
 - use DLMONTE_Python workflows
 - see if we can extend these ...

7. Provide support for NAMD workflows [VL - deadline?]:
-------------------------------------------------------
 - start with mono- and bi-layer structure generation (see designs/protoshape.py)
 - see what can be done for / with NAMD ...
