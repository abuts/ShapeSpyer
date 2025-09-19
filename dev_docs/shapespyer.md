# Developer documentation

This folder contains documentation dedicated for Shapespyer developers. 

## Installation, development and packaging

This section provides information about the Shapespyer package management.

We recommend using [uv](https://docs.astral.sh/uv/) for Shapespyer development. The following subsections
are written using [uv commands](https://docs.astral.sh/uv/reference/cli/#uv). Read about [the uv installation here](https://docs.astral.sh/uv/getting-started/installation/).
Read [how the uv manages projects here](https://docs.astral.sh/uv/guides/projects).

### Environment setup

After cloning the Shapespyer repository and navigating to the repository directory run the following command:

```console
uv sync
```

If you want to install the project environment with optional dependencies (like `mdtraj`), use the following command:

```console
uv sync --extra cg
```


It creates a project environment using the python version from `.python-version` and dependencies (both dev and project) from `pyproject.toml`.
If `.python-version` does not exist, it will create it based on `pyproject.toml`.
`uv sync` enforces the venv to use the python version specified in `.python-version`.

> NOTE! Developers do not have to activate the virtual environment created by uv.
> By default, `uv run` command uses the `project environment` automatically (if you're in the project directory)
> and tools installed via `uv tool install` use the `tool environment` automatically.

You can verify that the Shapespyer package is installed in the project environment by running:
```console
uv run shape --help
```

We can make the development a bit easier by making an editable user-wide installation of Shapespyer:
```console
uv tool install . -e
```

You can verify that the Shapespyer package is installed globally as a tool:

```console
shape --help
```
An editable installation of shapespyer tools allows you to validate modified code by running the tools directly.

### Tools installation for users

In order to install shapespyer tools from GitLab repository, run the following command:
```console
uv tool install git+https://gitlab.com/simnavi/shapespyer.git@main
```

### Adding new dependencies

You can add new dependencies (pandas in this example) to the project by running the following command:
```console
uv add pandas
```

or remove them:
```console
uv remove pandas
```

if you want the Shapespyer tools which are installed globally to use the new depenency, reinstall them by running
```console
uv tool install . -e --force
```
On the other hand, you can run `uv run shape` with the `shape` using the new dependency right after running `uv add`.


If you just want to test a new dependency without adding it to the project run the following command:
```console
uv pip install pandas
```
In that case, a new dependency will be installed into your project environment, but won't be added to `pyproject.toml`.
using `uv sync` will remove all the dependencies, which are not specified in `pyproject.toml`.

If you want to add a dependency to a separate dependency group, for example `sphinx` for the `[doc]` group, use the following command:
```console
uv add sphinx --group doc
```
You can use a shortcut to the `--group dev` when adding dependencies to the `[dev]` group:
```console
uv add ruff --dev
```

If you want to use a different group environment (in documentation building pipeline, for example), use:
```console
uv sync --group doc
```

Or install all groups at once:
```console
uv sync --all-groups
```

You can always check the project dependencies by checking `pyproject.toml` or by running:
```console
uv tree
```

To check what dependencies are installed in the project environment run:
```console
uv pip tree
```


### Adding new tools to the Shapespyer package

In case you want to create a new tool for the shapespyer package youll have to do the following steps:

1. Put the new script into `./scripts/` directory.
2. Find the `[project.scripts]` section in `pyproject.toml`
3. Write down the entry point in the format `<NAME> = scripts.<python script file>:<entry function>`
4. If you want to add a new bash script as a tool, create a new function in `bash_cli.py` 
following other functions as an example and use it as a tool entry point. 

Python scripts have to be named according to PEP8.

After new scripts are added to `pyproject.toml` they can be called and tested via `uv run <NAME>`.

In order to make the tool usable user-wide reinstall the Shapespyer tools:
```console
uv tool install . -e --force
```


### Upgrading python

To update the python version for the project environment (for example 3.14) run:
```console
uv python pin 3.14
```

This may raise issues with dependencies, that do not support the specified python version.


### Testing new code

In order to validate new code before it is pushed to the remote repository, make sure to install the tools.
Reinstall the tools user-wide before running bench tests or any other bash scripts that call shapespyer tools by running:
```console
uv tool install . -e --force
```

### Other relevant information about uv

- `uv tool install` installs only project dependencies for tools and ignores other groups.
- `uv sync` creates a `uv.lock` file in case it is missing. Developers don't have to touch it, it is managed by `uv`.
- users only have to run `uv tool install` on the repository / wheel file / local directory / pypi package to start using shapespyer CLI.
- use `uv lock --upgrade-package <NAME>` to bump the version of a dependency in a lock file.
- use `uv version --bump <BUMP>` to bump the project version manually before commit, or in the pipeline
- `uv run` ensures that the command runs within the python project environment. That means we can run tools without manually activating venv.
That means the tool has to be a part of the [dev] or project dependencies from `pyproject.toml` and the env has to be synced `uv sync`.
It can be used for example to run your tests `uv run pytest` or to use other tools `uv run ruff check .`.


## Modules documentation

 - shapes/  
   - [basics/](basics.md)

## Legend

This documentation uses a simplified version of the UML class diagram connections which relies on three connection types.

```mermaid

classDiagram
ClassA --|> ClassB : Inheritance
ClassG --> ClassH : Association
ClassK ..> ClassL : Dependency
```

#### Inhertiance:

`ClassA` is derived from `ClassB`.

code example:
```python
class ClassA(ClassB):
    pass
```

#### Association:

`ClassG` contains an attribute, referencing an instance of `ClassH`.

code example:
```python
class ClassG:
    def __init__(self):
        self.h = ClassH()
```

#### Dependency

`ClassK` has a method, which takes an instance of `ClassL` as a parameter.
code example:
```python
class ClassK:
    def method1(self, l: ClassL):
        pass
```
