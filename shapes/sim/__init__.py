"""`shapes.sim` - engine-agnostic molecular-simulation system setup.

The engine-agnostic core: the four value classes (`ComponentData`, `IonData`,
`SolventData`, `SaltData`) and the resolver `SolvatedSystem`, plus the `Engine`
protocol. Concrete backends (e.g. `shapes.sim.gromacs.GromacsEngine`) live in their
own modules and are injected into `SolvatedSystem` by the caller.
"""

from shapes.sim.data import ComponentData, IonData, SaltData, SolventData
from shapes.sim.system import Engine, SolvatedSystem

__all__ = [
    "ComponentData",
    "IonData",
    "SaltData",
    "SolventData",
    "SolvatedSystem",
    "Engine",
]
