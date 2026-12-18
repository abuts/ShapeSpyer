This document presents the workflows and connections in the shapes.basics module.

## Connections between classes

### Quick tip: adding new options

1. Choose the fitting category class for your new option and navigate to it in shapes/basics/options.py.
2. In the chosen sub-category class (for example MembraneOptions) add a new option:
    - If it's simply an attribute and does not need any setting logic, add it 
    to the `__init__` method:
        ```python
        class MembraneOptions:
            def __init__(self):
                self.new_option = 0
        ```
    - If the new option requires some validation logic, add it as a property:
        ```python
        class MembraneOptions:
            def __init__(self):
                self._new_option = 0

            @property
            def new_option(self):
                return self._new_option

            @new_option.setter
            def new_option(self, value):
                if value < 0:
                    raise ValueError
                self._new_option = value
        ```

3. If the setter reads another attribute (its `prime`), just read it directly -
there is no registration step. For a prime on another class, hold a reference to
that class and read through it:
    ```python
    class MembraneOptions:
        def __init__(self, flag_opts):
            self.flag_opts = flag_opts
            self._new_option = 0

        @property
        def new_option(self):
            return self._new_option

        @new_option.setter
        def new_option(self, value):
            self._new_option = -value if self.flag_opts.old_flag else value
    ```
    Then add the edge to the dependency graph below and make sure every caller
    (`parseCLI`, `OptionsSerDes.deserialize`, `project`) assigns the prime before
    the dependent.

4. Add the new option to the InputParser class from shapes/basics/input.py.
Don't forget to use the helper functions available in InputParser in case
you want to parse lists.
    ```python
    class InputParser:
        def _make_parser(argv):
            ...
            parser.add_argument("--new_option")
        
        def parseCLI(self, argv, options):
            ...
            if args.new_option:
                options.membrane.new_option = int(args.new_option)
    ```

5. Add the new option to the Serialize/Deserialize class in shapes/basics/options.py:
    ```python
    class OptionsSerDes:
        @staticmethod
        def serialize(opts):
            ...
            "membrane": {
                "new_option": opts.membrane.new_option,
            }
        ...
        @staticmethod
        def deserialize(opts):
            ...
            membrane = options.get("membrane", {})
            opts.membrane.new_option = membrane.get("new_option")
    ```
    The real OptionsSerDes class relies on default values, so ammend these as well.


### Class info

This section contains diagram that will allow you to get a deeper understanding 
of how options and utils classes are connected.

```mermaid
---
title: Connections between classes in input.py, options.py and utils.py
---
classDiagram
%% input.py
class InputParser{
parseCLI()
}
%% options.py class definitions
class Layers{
int quantity
float dmin_scaling
float cavr_scaling
}
class ShapeType{}
class ShapeOptions{
ShapeType type
float dmin
flaot cavr
Fill fill
int nmols
int lring
Layers layers
int turns
int nstep
list[str] density_names
list[float] dens_range
list[float] offset
ShapeOrigin origin
flaot slv_buff
float abs_slv_buff
}
class MoleculeOptions{
list[int] mint
list[int] mext
int id
list[int] ids
str resnm
list[str] names
list[list[float]] fracs
list[list[int]] norm_fracs
list[list[float]] cumulative_fracs
int msurf
list[str] dbkinks
}
class LatticeOptions{
int nlatx
int nlaty
int nlatz
}
class MembraneOptions{
int nside
float zsep
}
class FlagOptions {
bool fxz
bool rev
bool wav
bool alignz
bool inpbox
}
class AngleOptions{
float alpha
float theta
}
class InputOptions {
str full_path
str path
str file
str base
str ext
}
class OutputOptions{
bool must_add_suffixes
str full_path
str path
str file
str base
str ext
}
class Options{
ShapeOptions shape
MoleculeOptions molecule
LatticeOptions lattice
MembraneOptions membrane
FlagOptions flag
AngleOptions angle
InputOptions input
OutputOptions output
}

%% utils.py class definitions

class WriterHandler{
Options options
str dfout
ioFile writer
str rem

update_nmr_suffix()
update_cavr_suffix()
write_output()
}
class ReaderHandler{
Options options
list dfinp
str rems_inp
list[MoleculeSet] mols_in

read_input()
}
class StructurePlacer{
Options options
float rlen
Box box
MolecularSystem molsys

place()
}
class Generator{
WriterHandler writer_handler
ReaderHandler reader_handler
Box box
Options options
list[MoleculeSet] mols_in
list[MoleculeSet] mols_out
list[int] mol_distr
int mol_total_count

order_species()
read_input()
dump_file()
generate_densities()
generate_smiles()
generate_shape()
}

%% input.py dependencies
InputParser ..> Options : Creates or modifies

%% options.py associations
MoleculeOptions --> ShapeOptions
Options --> ShapeOptions
Options --> MoleculeOptions
Options --> LatticeOptions
Options --> MembraneOptions
Options --> FlagOptions
Options --> AngleOptions
Options --> InputOptions
Options --> OutputOptions

%% options.py dependencies
ShapeOptions ..> ShapeType
ShapeOptions ..> Layers

%% utils.py associations
WriterHandler --> Options
ReaderHandler --> Options
StructurePlacer --> Options
Generator --> WriterHandler
Generator --> ReaderHandler
Generator --> Options
Generator --> StructurePlacer

```

## Attribute Dependency flow

A property (dependent) may read another attribute in its setter; each
setter validates its own value and raises `ValueError` on bad input. 
Consistency is established by assigning attributes in
dependency order. When a caller changes a prime after
the fact, it must re-assign the dependents (or assign the whole value, e.g.
`shape.layers`) to re-run their setters.

Edges below are `prime -> dependent`; set primes before dependents.

```mermaid
flowchart LR
    resnames --> molids
    stype --> molids
    stype --> fill
    stype --> dmin
    fill --> rmin
    dmin --> rmin
    rmin --> lring
    rmin --> nmols
    nmols --> layers
    layers --> fracs
```