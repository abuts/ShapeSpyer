.. _Intro:

**Introduction**
================

**DOI:10.5281/zenodo.19074587** (all versions)  - https://zenodo.org/records/19074587
**DOI:10.5281/zenodo.19074588** (ver.0.2.5.dev) - https://zenodo.org/records/19074588

Started in April 2020, the Shapespyer project is a thriving collaboration between 
**SCD (Andrey Brukhno, Shapespyer team)**, **ISIS (James Doutch, Arwel Hughes)** 
and **Diamond (Tim Snow, Yuriy Chaban)**, funded by and developed under the umbrella 
of the **Ada Lovelace Centre (ALC)**, aiming to support and facilitate interdisciplinary 
research by bridging between theoretical analysis, computer simulation and experimental 
studies.

Historical perspective
----------------------

There have been a number of projects which have set out to embed atomistic modelling 
approaches into the analysis workflows for small-angle scattering - most significantly 
the CCP-SAS project funded by the EPSRC and NSF.  This project largely focussed on 
biological structures such as proteins and protein/RNA complexes.  The software reviews 
conducted by STFC/UKRI and Diamond SAS groups concluded that something was required for 
'soft matter' i.e. surfactants, polymersomes, lipid assemblies and so forth.  
This led James Doutch (ISIS) and Tim Snow (Diamond) to initiate discussion with 
John Purton (Multiscale Chemistry group, SCD, Daresbury laboratory), who had extensive 
experience from the CCP5 program and invited their associate Andrey Brukhno to take this 
work on and lead the team of coding experts at Daresbury to take this work on when it 
was selected for funding by the Ada Lovelace Centre.

Project objectives
------------------

The primary goal of the project is to equip Small Angle Scattering (SAS) and Neutron 
Reflectometry (NR) experimentalists at ISIS and Diamond facilities in RAL with a set 
of simulation and analytical protocols allowing for the verification of hypotheses and 
theoretical models of complex molecular nanoaggregates via direct correlation of SAS and 
NR experiments to detailed computer simulations.

In turn, it is anticipated that this would facilitate the automation of common, routine,
tasks associated with the creation, simulation and analysis of complex multicomponent
aggregates, which would both simplify and standardise the use of simulations in analyses
of SAS and NR experiments. With this in mind, the Shapespyer software package has been
developed as an experimentalist-oriented Python framework providing a straightforward
workflow to facilitate the analysis of self-assembled nanostructures, ubiquitous in
soft condensed matter, and specifically those with biomolecular applications.

Package description
-------------------

Repository: https://gitlab.com/simnavi/shapespyer

Documentation: https://simnavi.gitlab.io/shapespyer.io/

**Shapespyer** package provides a *Python library* (APIs) and *Python/Bash scripts*
for automating highly parallel simulation workflows to facilitate preparation and
running atomistic and/or coarse-grain molecular simulations with the focus on
condensed soft matter systems. The package also includes tools for post-simulation
analyses.

Motivation
----------

In the domain of soft matter and biomolecular simulation, the task of preparing
complex molecular structures of interest is both challenging and tedious. The naive
approach using an initial configuration with randomised positions of solute molecules
is most often fruitless due to the complexity of the (unknown) pathways that lead
to self-assembly of any particular shape of a molecular aggregate. Unfortunately,
pre-equilibration into and further relaxation of a specific molecular complex
can easily require simulation times way beyond what is reachable in a practical
simulation scenario. Therefore, *it is vital to have efficient tools facilitating
the generation and initial equilibration of pre-assembled molecular complexes with
predetermined composition and structure.* This is precisely the purpose of the
**Shapespyer** package.

Key features
------------

* **The package** comprises tools for generation of pre-assembled complex molecular
  structures of various predetermined shapes to seed molecular dynamics (MD) or
  Monte Carlo (MC) simulations aimed at studying equilibration and relaxation processes
  in soft matter and biomolecular systems.

* **Python Library with APIs** for creation and manipulation of homo- and hetero-
  geneous molecular aggregates (complexes). The library provides general-purpose
  APIs tailored for 'ease-of-use' in Jupiter-notebooks and stand-alone scripts.

* **Automated highly parallel workflows** for preparation and running of atomistic 
  and coarse-grain MD simulations using Gromacs and NAMD engines, but also extensible 
  for using other engines, e.g. DL_MESO and DL_POLY.

* **Helper tools** for semi-automated analyses of density distributions, cluster and 
  subcluster recognition and evolution, including cluster number and size distributions, 
  gyration radii and moments of inertia projected onto the three principal axes, and more.

Contributors
------------

**Andrey Brukhno** (Scientific Computing, Daresbury Laboratory, STFC/UKRI) - the code 
originator and lead of the development team; AB has a wealth of experience in condensed 
soft matter modelling, including Monte Carlo and molecular dynamics simulation on both 
atomistic and coarse-grain levels; in the past AB contributed to DL_MONTE and DL_POLY 
packages.

**Michael Seaton** (Scientific Computing, Daresbury Laboratory, STFC/UKRI) - expert 
in mesoscale simulation and Lattice Boltzmann methodology. As the author of DL_MESO 
package, MS introduced in Shapespyer the workflows for DPD simulations.

**Valeria Losasso** (Scientific Computing, Daresbury Laboratory, STFC/UKRI) - expert 
in atomistic and coarse-grain simulations of biomolecular membranes; VL introduced 
the workflows for NAMD simulations of planar lipid mono- and bi-layers.

**Mariam Demir** (Scientific Computing, Daresbury Laboratory, STFC/UKRI) - postgraduate 
student who worked on Shapespyer between September 2023 - February 2024; MD refactored 
the inputs in OOP style and introduced YAML-based input/output for the workflows, 
but also worked on the development of APIs for collecting molecular topology metadata.

**Saul Beck** (Scientific Computing, Daresbury Laboratory, STFC/UKRI) - postgraduate 
student who worked on Shapespyer between September 2024 - February 2025; SB introduced 
DCD trajectory IO ports and atomistic to coarse-grain conversion capabilities. 

**Ales Kutsepau** (Data Management and Scientific Computing, ESS, DTU, Denmark) - 
computer scientist, since January 2025 working on the development of a graphical user 
interface (GUI) for the Shapespyer package; AK greatly refactored IO workflows and APIs 
for detangling and validating user inputs but also introduced user project workflows 
for the backend.

LICENSE
-------

This software is provided under the BSD-3-Clause License, see *shapespyer/LICENSE*.

Copyright (C) April 2020 - March 2026, Dr Andrey Brukhno, Daresbury Laboratory,
Science and Technologies Facilities Research Council (UKRI). All rights reserved.

Copyright (C) January 2024 - March 2026, Dr Michael Seaton, Daresbury Laboratory,
Science and Technologies Facilities Research Council (UKRI). All rights reserved.

Copyright (C) January 2024 - March 2026, Dr Valeria Losasso, Daresbury Laboratory,
Science and Technologies Facilities Research Council (UKRI). All rights reserved.

Copyright (C) September 2023 - February 2024, MSc Mariam Demir, Daresbury Laboratory,
Science and Technologies Facilities Research Council (UKRI). All rights reserved.

Copyright (C) September 2024 - February 2025, MSc Saul Beck, Daresbury Laboratory,
Science and Technologies Facilities Research Council (UKRI). All rights reserved.

Copyright (C) January 2025 - March 2026, Dr Ales Kutsepau, DMSC, ESS, Technical 
University of Denmark (DTU). All rights reserved.

For attribution of contributions see the code and the documentation.

Redistribution and use in source and binary forms, with or without modification, 
are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, 
   this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice, 
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of the contributors
   may be used to endorse or promote products derived from this software without
   specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY
EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES
OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED.
IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT,
INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT
NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY,
WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY
OF SUCH DAMAGE.

..
  For more details see *README.md*.
