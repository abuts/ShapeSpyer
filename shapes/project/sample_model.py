from pathlib import Path

from scripts.bash_cli import call_script
from shapes.project.core import (
    BaseAsset,
    Ion,
    Ions,
    Solvent,
)
from shapes.project.structure import Structure


class SampleModel(BaseAsset):
    def __init__(self, structure, *args, **kwargs):
        super().__init__(**kwargs)
        self.ions = Ions(**kwargs)
        self._counter_ion: Ion | None = None
        self.solvent = Solvent.load("TIP3")
        for arg in args:
            if isinstance(arg, Ion):
                self.ions.append(arg)
        self._structure: Structure = structure

    @property
    def structure(self):
        return self._structure

    @structure.setter
    def structure(self, value):
        self._structure = value
        self._structure.change_manager(self._manager)
        self._structure.components.change_manager(self._manager)

    @property
    def counter_ion(self):
        return self._counter_ion

    @counter_ion.setter
    def counter_ion(self, value: Ion):
        self._counter_ion = value
        self._counter_ion.change_manager(self._manager)

    def assemble(self):
        self.structure.assemble()
        struct_path = self.structure.paths[0]

        temp_setup_dir = self._manager.setup_sample_model(struct_path)

        # SampleModel assembly is done through gmx-setup-equil.bsh
        # assembling with multiple main components and multiple c-ions requires further
        # development
        if len(self.structure.components) > 1:
            raise NotImplementedError("Cannot assemble with multiple components")
        # number of ions can be matched with the structure molecules via -1 flag
        # the script allows only one molecule, need a pythonic implementation
        args = [
            str(struct_path),
            self.structure.components[0].name,
            self.structure.components[0].atom_count,
        ]
        if self.counter_ion:
            args.append(self.counter_ion.name)
        if len(self.ions) > 0:
            args.append(self.ions.amount)
            for ion in self.ions:
                args.append(ion.name)

        call_script("gmx-setup-equil.bsh", *args, cwd=temp_setup_dir)

        self._manager.finalize_sample_model(temp_setup_dir, self.name)

    @property
    def path(self) -> Path | None:
        for item in self.paths:
            if item.stem == self.name:
                return item
        return None
