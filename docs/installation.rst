.. _install:

**Installation**
================

**Authors: Andrey Brukhno, Ales Kutsepau**

This section provides information about the Shapespyer package installation and management.

Prerequisites
-------------

- Gromacs version 2018+ (using modern ``gmx`` wrapper) is installed
- Sufficient computational resources are available on the system: 
  at least 8 logical CPU threads and RAM of at least 8 GB.
- Alternatively, after the system preparation done on a local workstation, the user might want to carry 
  out simulations on a remote HPC cluster, in which case the script ``gmx-equilibrate`` needs to be either 
  called from the HPC queue submission script(s) or modified by the user accordingly.

Installation from source (scripts and APIs)
-------------------------------------------

- Upon downloading and unpacking the package (or cloning the repository from GitLab), the user is advised 
  to add the full path to the ``shapespyer/scripts`` directory to user's environment variable ``PATH``, so 
  that all the scripts can be automatically found and launched by their full names (i.e. with extensions) 
  without specifying the full path on the command line. That is, assuming that the package was unpacked 
  into user's ``$HOME`` directory, one can enter the following command in a terminal, or add it to user's 
  ``.bashrc`` file (so that it is executed automatically upon starting a new terminal session):

.. code-block:: text

  $ export PATH=$PATH:$HOME/shapespyer/scripts

- To install Shapespyer in user's local virtual environment, use the following command from within 
  ``shapespyer/`` directory:

.. code-block:: text

  $ source ./pip-install.bsh $(pwd)

or, equivalently,

.. code-block:: text

  $ . ./pip-install.bsh $(pwd)

.. note::
  It is important to prepend the script name with either ``source`` or separate dot and use ``$(pwd)`` 
  (not . nor ./), because the path to ``shapespyer`` needs to be expanded into the absolute path, 
  so that all the scripts can be found from anywhere within the user workspace!

.. note::
  The above commands automatically add ``<path_to>/shapespyer/scripts`` to the ``$PATH`` variable.

To verify that the Shapespyer package has been correctly installed as a set of scripts in the *user-wide 
environmemt*, try to produce the help page of one of the scripts, e.g.:

.. code-block:: text

  $ smiles.py --help

or any other script found in ``shapespyer/scripts``, e.g.:

.. code-block:: text

  $ shape.py --help

.. note::

  If the user opts for standard installation route via ``pip install`` (i.e. *not using ``uv``* 
  descibed below), all scripts found in ``shapespyer/scripts`` folder must be called by 
  their full names with extensions (e.g., ``smiles.py`` or ``shape.py``) and *not as tool aliases* 
  (without extensions).


Installation using `pip`
------------------------

Shapespyer package is also available from PyPi.org - the centralised Python repository. That is, 
it can be installed using pip:

.. code-block:: text

  $ pip install shapespyer

In order to be able to run tutorials in Jupyter notebooks and use some optional functionalities,
the user might need to install additional dependencies, which can be added as follows:

.. code-block:: text

  $ pip install shapespyer[extras]


Installation using `uv`
-----------------------

As a very efficient and flexible **alternative to pip**, we recommend using **uv** (https://docs.astral.sh/uv/)
for Shapespyer installation and management.

You can read about *installation of uv* here: https://docs.astral.sh/uv/getting-started/installation/
and how uv manages projects here: https://docs.astral.sh/uv/guides/projects/.

In the following subsections we use *uv commands* (https://docs.astral.sh/uv/reference/cli/#uv).


Installing scripts as `uv tools` (no API)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Shapespyer scripts can be installed as a **set of tools** in the **user-wide environment**. 
Installing Shapespyer as `uv tools` allows user to access all its Python and Bash scripts
from any directory without adding the package to an active virtual environment and skipping
the script extensions (`.py` or `.bsh`).

The command to install Shapespyer from PyPi using `uv` is:

.. code-block:: text

  uv tool install shapespyer

To install from branch `main` of the GitLab repository:

.. code-block:: text

  uv tool install git+https://gitlab.com/simnavi/shapespyer.git@main

To install from source upon downloading and unpacking the package (i.e. from within ``shapespyer/``):

.. code-block:: text

  uv tool install .

To verify that the Shapespyer package has been correctly installed as a `set of uv tools` in the *user-wide 
environmemt*, run:

.. code-block:: text

  shape --help

.. note::
  The tool named ``shape`` is actually an alias for the script ``shape.py`` found 
  in ``shapespyer/scripts``.


Project environment setup with `uv`
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

After cloning the Shapespyer repository and navigating to directory ``shapespyer/`` run:

.. code-block:: text

  uv sync

This command installs Shapespyer and all its standard dependenies in the local virtual environment 
``shapespyer/.venv``.

.. note::
  The virtual environment created by `uv` within ``shapespyer/`` directory is specific for the package 
  and `uv` treats it as an **internal project environment**, allowing the user to utilize `uv` 
  functionality **without activating this environment**. If you want to utilize `uv` functionality 
  within a pre-existing **active** virtual environment (i.e. `external` as opposed to `internal` 
  in the above sense), please refer to the `uv documentaion <https://docs.astral.sh/uv/pip/environments/>`_ .

To run the Shapespyer scripts installed as `uv tools` in the **user-wide environmemt** use ``uv run`` 
command, e.g.:

.. code-block:: text

  uv run shape

To setup the environment with optional dependencies, e.g. to access `NGLView` visualisation library 
in Jupyter notebooks, use the following command:

.. code-block:: text

  uv sync --extra extras

.. note::
  ``uv sync`` enforces `venv` to use the Python version specified in `.python-version` or `pyproject.toml`.

.. note::
  If you have a local Python environmemt already active (e.g., conda env or venv),
  it is recommended to **deactivate it before running `uv sync`**. 
  
.. note::
  If a pre-existing Python environment is not deactivated before running ``uv sync``, 
  `uv` will produce a message similar to the following: 
   
  **warning: `VIRTUAL_ENV=/home/user/.venv-3.12` does not match the project environment path `.venv` 
  and will be ignored; use `--active` to target the active environment instead**
  
  *We strongly discourage the user from following this advice, because otherwise you may end up 
  replacing that virtual environment with the one containing only Shapespyer (and its dependencies)!*

Installing Shapespyer as a dependency with `uv`
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Shapespyer Python libraries (APIs) and scripts can be installed as dependencies to another project 
using `uv`.

To install Shapespyer libraries from PyPi to an already existing project managed by `uv`:

.. code-block:: text

  uv add shapespyer

To install Shapespyer libraries as a dependency from GitLab to an already existing project managed by `uv`:

.. code-block:: text

  uv add git+https://gitlab.com/simnavi/shapespyer.git@main

To create a new uv project with Shapespyer as a dependency execute the following commands:

.. code-block:: text

  uv init --template git+https://gitlab.com/simnavi/shapespyer.git@main
  uv sync

In order to run Shapespyer scripts added as `uv tools` to an already existing project one has 
to use `uv run`, e.g.:

.. code-block:: text

  uv run shape