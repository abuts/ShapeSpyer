# Developer documentation

This folder contains documentation dedicated for Shapespyer developers. 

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
