.. _install:

**Installation**
================

This section provides information about the Shapespyer package installation and management.

Prerequisites
-------------

- Gromacs version 2018+ (using modern ``gmx`` wrapper) is installed
- Sufficient computational resources are available on the system: 
  at least 8 logical CPU threads and RAM of at least 8 GB.
- Alternatively, the user might want to run simulations on a remote HPC cluster (perhaps, after 
  the system preparation done on a local workstation), in which case the script ``gmx-equilibrate`` 
  needs to be either called from the HPC queue submission script(s) or modified by the user accordingly.

- Upon downloading and unpacking the package, the user is advised to add the ``shapespyer/scripts`` directory
  to user's environment variable called ``PATH``, so that all the scripts can be automatically found 
  and launched by the system. For example, assuming that the package was unpacked into user's ``$HOME`` 
  directory, one can enter the following command in a terminal, or add it to user's ``.bashrc`` file:

.. code-block:: text

  export PATH=$PATH:$HOME/shapespyer/scripts

- To install Shapespyer in user's local Python environment run the following command
  from within ``$HOME/shapespyer/``:

.. code-block:: text

  source ./pip-install.bsh $(pwd)

.. note::
  It is important to type ``$(pwd)`` (not . nor ./), because it needs to expand into
  the absolute path so that all the scritps can be found from anywhere within your workspace!

.. note::
  The above command automatically adds ``$HOME/shapespyer/scripts`` to
  ``$PATH`` variable.


Package management with `uv`
----------------------------

As a very efficient and flexible **alternative to pip**, we recommend using **uv** (https://docs.astral.sh/uv/)
for Shapespyer installation and management.

You can read about *installation of uv* here: https://docs.astral.sh/uv/getting-started/installation/
and about how uv manages projects here: https://docs.astral.sh/uv/guides/projects/.

In the following subsections we use *uv commands* (https://docs.astral.sh/uv/reference/cli/#uv).

Environment setup
~~~~~~~~~~~~~~~~~

After cloning the Shapespyer repository and navigating to the repository directory run:

.. code-block:: text

  uv sync

This will install Shapespyer and all its standard dependenies in local environment `.venv`.

To setup the environment with optional dependencies (e.g. `mdtraj`), use the following command:

.. code-block:: text

  uv sync --extra cg

.. note::
  ``uv sync`` enforces the `venv` to use the python version specified in `.python-version` or `pyproject.toml`.


Installation of tools
~~~~~~~~~~~~~~~~~~~~~

In order to install Shapespyer as a **set of tools** from GitLab repository, run the following command:

.. code-block:: text

  uv tool install git+https://gitlab.com/simnavi/shapespyer.git@main

You can get the same effect upon downloading and unpacking the package by running (from ``$HOME/shapespyer``):

.. code-block:: text

  uv tool install .

To verify that the Shapespyer package is installed as a `tool` in the *user-wide environmemt* run:

.. code-block:: text

  shape --help

.. note::
  Installing Shapespyer as `uv tools` allows user to access all its Python and Bash scripts
  from any directory and without `.py` or `.bsh` extensions.
