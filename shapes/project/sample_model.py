from pathlib import Path

from scripts.bash_cli import call_script
from shapes.project.core import (
    BaseAsset,
    Ion,
    Ions,
    Solvent,
)
from shapes.project.structure import Structure, Ring, Lattice, DiscreteStructure


class SampleModel(BaseAsset):
    def __init__(
            self, 
            structure: Structure | None = None,
            *ions: Ion,
            name: str | None = None,
            paths: list[str | Path] | None = None,
        ) -> None:
        super().__init__(name=name, paths=paths)
        self.ions = Ions()

        self.structure: Structure = structure if structure else Ring()

        self.solvent = Solvent.load("TIP3")
        for ion in ions:
            if isinstance(ion, Ion):
                self.ions.append(ion)

    def assemble(self):
        # validations
        if isinstance(self.structure, DiscreteStructure):
            components = self.structure.components
        elif (isinstance(self.structure, Lattice) 
              and self.structure.substructure is not None):
            components = self.structure.substructure.components
        else:
            raise TypeError("Unexpected structure type in the SampleModel.")

        if len(components) == 0:
            raise ValueError("Can't assemble without any components.")
        
        for component in components:
            if len(component.paths) < 2:
                raise FileNotFoundError(
                    "Make sure that both topology and structure files are present. "
                    f"{component.paths} is not enough to assemble."
                )
        
        solute_names = [comp.name for comp in components]
        solute_names = ",".join(solute_names)
        solute_atom_nums = [comp.number_of_atoms for comp in components]
        if len(solute_atom_nums) < len(components) or 0 in solute_atom_nums:
            raise ValueError("Can't assemble without all the components' atom numbers.")
        solute_atom_nums = ",".join(map(str, solute_atom_nums))
        c_ions = [comp.counter_ion for comp in components]
        if None in c_ions:
            raise ValueError("Can't assemble without all the components' counter-ions.")
        c_ion_names = [c_ion.name for c_ion in c_ions if c_ion is not None]
        if len(c_ion_names) < len(components):
            raise ValueError("Can't assemble without all the components' counter-ions.")
        c_ion_names = ",".join(map(str, c_ion_names))

        if self.ions.match_structure_components:
            salt_pairs_num = -1 
        else:
            salt_pairs_num = self.ions.amount_of_pairs

        args = [
            solute_names,
            solute_atom_nums,
            c_ion_names,
            salt_pairs_num
        ]

        if len(self.ions) == 2:
            args.append(self.ions[0].name)
            args.append(self.ions[1].name)
        elif len(self.ions) != 0:
            raise NotImplementedError("Can only add pairs of ions or use the default.")

        # assembly
        self.structure.assemble()
        struct_path = self.structure.path

        args.insert(0, str(struct_path))

        if struct_path is None:
            raise RuntimeError("Structure was assembled but not found")
        temp_setup_dir = self._manager.setup_sample_model(struct_path)

        call_script("gmx-setup-multi.bsh", *args, cwd=temp_setup_dir)

        self._manager.finalize_sample_model(temp_setup_dir, self.name)

    @property
    def path(self) -> Path | None:
        for item in self.paths:
            if item.stem == self.name:
                return item
        return None
