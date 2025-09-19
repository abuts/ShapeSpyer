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

3. In case you want your new property setter to use the value of another
attribute within the same class, you'll have to do the following:
    - make sure the class is derived from `ValidatedAttrs`.
    - add the new property with the validation in its setter, for example:
        ```python
        class MembraneOptions(ValidatedAttrs):
            def __init__(self):
                self.old_option = 42
                self._new_option = 0

            @property
            def new_option(self):
                return self._new_option

            @new_option.setter
            def new_option(self, value):
                if self.old_option == 42:
                    self._new_option = -value
                else:
                    self._new_option = value
        ```
        In this case, the `new_option` is considered to be a dependent property, 
        while the `old_option` is a prime attribute.

    - Register the dependency in the container `Options` class:
        ```python
        class Options
            def __init__(self):
                self.membrane = MembraneOptions()
                val = Validator()
                val.set_dependency("old_option", "new_option", self.membrane)
        ```

4. In case you want your new property setter to use the value of another 
attribute of a different class:
    - make sure that both classes are derived from `ValidatedAttrs`.
    - add the new property with the validation in its setter:
        ```python
        class FlagOptions(ValidatedAttrs):
            self.old_flag = False

        class MembraneOptions(ValidatedAttrs):
            def __init__(self, flag_opts):
                self.flag_opts = flag_opts
                self._new_option = 0

            @property
            def new_option(self):
                return self._new_option

            @new_option.setter
            def new_option(self, value):
                if self.flag_opts.old_option:
                    self._new_option = -value
                else:
                    self._new_option = value
        ```
        In this case, the `new_option` is considered to be a dependent property, 
        while the `old_option` is a prime attribute.

    - make sure the dependent object is instantiated with a reference to the
    prime object.
    - Register the dependency in the container `Options` class:
        ```python
        class Options
            def __init__(self):
                self.flag = FlagOptions()
                self.membrane = MembraneOptions(self.flag)
                val = Validator()
                val.set_dependency("old_option", "new_option", self.flag, self.membrane)
        ```

5. Add the new option to the InputParser class from shapes/basics/input.py.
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

6. Add the new option to the Serialize/Deserialize class in shapes/basics/options.py:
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
class Listener{

update()
}
class ValidatedAttrs{
Dict[str, Exception] invalid_attributes

add_validator()
register_invalid_attributes()
add_listener()
}
class Layers{
int quantity
float dmin_scaling
float cavr_scaling
}
class ShapeType{}
class Validator{
set_dependency()
validate_dependencies()
}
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
Validator validator
bool attributes_are_valid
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
Options --> Validator
Options --> ShapeOptions
Options --> MoleculeOptions
Options --> LatticeOptions
Options --> MembraneOptions
Options --> FlagOptions
Options --> AngleOptions
Options --> InputOptions
Options --> OutputOptions

%% options.py dependencies
Listener <..> ValidatedAttrs
ValidatedAttrs <..> Validator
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
%% options.py inheritance/realization
Layers --|> ValidatedAttrs
ShapeType --|> ValidatedAttrs
ShapeOptions --|> ValidatedAttrs
MoleculeOptions --|> ValidatedAttrs

```

## Attribute Dependency flow

Note: attributes are called properties if they have custom setters.

If one property (dependent) uses a value of another attribute (prime) in its setter, we want to trigger validations of the dependent property every time the prime attribute is updated.
- You can register a dependency of one property on another attribute using a `Validator` instance. 
- In order for the dependency to work, the prime class and the dependent class have to be derived from the `ValidatedAttrs` class.
- When you set a dependency using a `Validator` instance, you provide the prime object's reference, the name of the prime attribute, the name of the dependent property and optionally the dependent object's reference.
- If you don't provide the dependent object's reference, it is assumed that both attributes (prime and dependent) belong to the prime object. The `Validator` stores references.

In the event the prime attribute's value is updated:

- The prime object's (`ValidatedAttrs`) setter method is called, which calls a `Validator` instance to validate the dependent attributes.  
- The `Validator` looks up if there are any dependencies registered for the provided prime attribute name and the prime object's class name.
- For each dependent attribute, the `Validator` reads it's value and tries to set the dependency with the current value.
- If the current dependent value is compatible with the prime value nothing happens - the validation is successful.
- If the dependent value's setter raises an Exception, the `Validator` catches it and puts into the dependent object's (`ValidatedAttrs'`) _invalid_attributes dictionary. 
- If any `Listener` instance was registered via the `ValidatedAttrs.add_listener()` method, their update methods are called with the name of the dependent property and the exception it raised.
- The user can read `invalid_attributes` property of `ValidatedAttrs` to see if it has any dependent attributes in an invalid state.
- Upon any update of a `ValidatedAttrs` attribute, it is removed from `invalid_attributes`.


#### Connections between ValidatedAttrs and Validator
```mermaid
flowchart TD

    idVal[Validator]

    idPO[PrimeObject]
    idPA[PrimeAttribute]
    idPO-- Contains --> idPA
    idDO[DependentObject]
    idDA[DependentAttribute]
    idDO-- Contains --> idDA

    idValMap[__dependency_map]
    idVal -- Contains --> idValMap
    idVal -- References --> idDO

    idValMap -- References by name --> idPO
    idValMap -- References by name --> idDO
    idValMap -- References by name --> idPA
    idValMap -- References by name --> idDA

    idVA[ValidatedAttrs]
    idVA -- References --> idVal


```

#### Dependent attributes validaton call flow

```mermaid
flowchart TD
    idGD["DependencyObject.DependentAttribute"]

    idVAP("PrimeObject.__setattr__(PrimeAttribute)")
    
    idVV("Validator.validate_dependencies()")
    idDS("DependentObject.__setattr__(DependentAttribute)")
    idValMap["Validator.__dependency_map"]
    
    
    idVAP -- calls --> idVV
    idVV -- Looks up DependentAttribute -->  idValMap
    idVV -- reads --> idGD
    idVV -- calls with the current value --> idDS
    
    idIA[DependentObject._invalid_attributes]
    idRIA("DependentObject.register_invalid_attributes()")
    idL[DependentObject._validation_listeners]

    idDS -- if exception is raised --> idRIA

    idRIA -- updates --> idIA
    idRIA -- calls update() of each Listener --> idL

    idPA["PrimeObject.PrimeAttribute"]
    idVAP -- sets --> idPA
    idDS -- reads the new value --> idPA
    

```

#### Serialization

ValidatedAttrs subpackage are derived from SerializableBase class, which allows using `.to_dict()` and `.from_dict()` methods.
Serialization functionality works by reading class attributes `_TO_SERIALIZE` to pick which attributes are serialized in `.to_dict()` and deserialized in `.from_dict()` methods, omitting default values. `_DEFAULTS` is used to reference the default values object, so that they won't be serialized.

If you create a new *Options class, derive it from `SerializableBase` in order to dump/read it's info to yaml files. You'll have to 
write down all attributes which are meant to serialize into `_TO_SERIALIZE` class attribute and assign an object with default values
to the `_DEFAULTS` class attribute if you want to ommit serializing default values.