from copy import deepcopy
import os
import shutil

import platformdirs

from shapes.basics.defaults import STRUCTURE_EXTENSIONS
from shapes.project.assets import Assets


class FileManager:
    def __init__(self):
        self._initialized = False
        if self._initialized:
            return

        self.app_path = platformdirs.user_data_dir("shapespyer", "SimNavi", roaming=True)

        self.path = os.path.join(self.app_path, "Assets")

        self.unbound_pa_path = os.path.join(self.app_path, "UnboundProjectAssets")


        self.components_path = os.path.join(self.path, "Components")
        os.makedirs(self.components_path, exist_ok=True)
        self.ions_path = os.path.join(self.components_path, "Ions")
        os.makedirs(self.ions_path, exist_ok=True)
        self.lipids_path = os.path.join(self.components_path, "Lipids")
        os.makedirs(self.lipids_path, exist_ok=True)
        self.surfactants_path = os.path.join(self.components_path, "Surfactants")
        os.makedirs(self.surfactants_path, exist_ok=True)

        self.type_path_map = {
            "Ion": self.ions_path,
            "Lipid": self.lipids_path,
            "Surfactant": self.surfactants_path,
        }

        self._project = None
        self._assets = Assets()
        self._initialized = True

    def __new__(cls):
        """Override the __new__ method to implement a singleton class.

        Returns
        -------
        Self
            a singleton instance of FileManager
        """
        if not hasattr(cls, "_instance"):
            cls._instance = super(FileManager, cls).__new__(cls)
        return cls._instance

    def _subtype_path(self, name):
        return os.path.join(self.path, name)

    def load_from_assets(self, ftype: str, name: str):
        asset_type = f"{ftype.lower()}s"
        meta_data = self._assets.find(asset_type, name=name)
        if not meta_data:
            raise LookupError(f"Asset with the name {name} not available")       

        unbound_asset_path = os.path.join(self.unbound_pa_path, ftype, name)
        os.makedirs(unbound_asset_path, exist_ok=True)

        new_paths = []
        for path in meta_data.get("paths", []):
            new_base = os.path.basename(path)
            new_path = os.path.join(unbound_asset_path, new_base)
            shutil.copyfile(path, new_path)
            new_paths.append(new_path)

        unbound_asset_data = deepcopy(meta_data)
        unbound_asset_data["paths"] = new_paths
        return unbound_asset_data

    def locate(self, type_name):
        if self._project is None:
            parent_path = self.app_path
        else:
            raise NotImplementedError

        type_path = os.path.join(parent_path, type_name)
        os.makedirs(type_path, exist_ok=True)
        return type_path

    def init_ionized(self, structure_path, sample_model_name):
        self.ionized_path = os.path.join(self.locate("SampleModel"), sample_model_name)
        os.makedirs(self.ionized_path, exist_ok=True)
        starting_structure = os.path.basename(structure_path)
        destination = os.path.join(self.ionized_path, starting_structure)
        shutil.copyfile(structure_path, destination)
        starting_root, _ = os.path.splitext(destination)
        return starting_root

    def locate_ionized(self, structure_path, amount):
        structure_root, _ = os.path.splitext(structure_path)
        return f"{structure_root}-ions{amount}"

    def finalize_solution(self, latest_root, sample_name, persist=True):
        ext = ".gro"
        latest_structure = f"{latest_root}-wTIP3{ext}"
        new_name = f"{sample_name}{ext}"
        destination = os.path.join(self.locate("SampleModel"), new_name)
        shutil.copyfile(latest_structure, destination)

        if not persist:
            # TODO purge all temporary ionized files at self.ionized_path
            raise NotImplementedError

        return destination

    def available_assets(self, type_name):
        type_path_map = {
            "Ion": self.ions_path,
            "Lipid": self.lipids_path,
            "Surfactant": self.surfactants_path,
        }
        assets = {}
        for subtype, path in type_path_map.items():
            assets[os.path.basename(path)] = tuple(
                (entry.name for entry in os.scandir(type_path_map[subtype]))
            )
        return assets

    def locate_component(self, component_type, component_name):
        # TODO in file manager make it so it scans not only directory names (user names)
        # but also files in them, building some kind of secondary map to lookup
        # both usernames and if it fails, residuenames
        structure_file_path = None
        topology_file_path = None

        type_path = self.type_path_map.get(component_type)
        if type_path is None:
            return None, None
        entries_path = os.path.join(type_path, component_name)
        entries = os.listdir(entries_path)
        if len(entries) == 0:
            raise FileNotFoundError(
                f"'{component_name}' is registered in the Assets Archive, but structure"
                " and topology files were not found."
            )

        if len(entries) > 2:
            raise UserWarning(
                f"Found unexpected files for '{component_name}' in the Assets Archive."
            )

        for entry in entries:
            _, ext = os.path.splitext(entry)
            full_path = os.path.abspath(os.path.join(entries_path, entry))
            if ext in STRUCTURE_EXTENSIONS:
                structure_file_path = full_path
            elif ext == ".itp":
                topology_file_path = full_path

        return structure_file_path, topology_file_path

    def save(self, type_name, structure_file_path, topology_file_path):
        save_path = os.path.join(self.components_path, type_name)
        if os.path.exists(save_path):
            os.rmdir(save_path)
        os.makedirs(save_path)

        if os.path.isfile(structure_file_path):
            base_name = os.path.basename(structure_file_path)
            destination = os.path.join(save_path, base_name)
            shutil.copyfile(structure_file_path, destination)
            structure_file_path = destination
        else:
            raise FileNotFoundError(
                f"Structure file {structure_file_path} does not exist"
            )

        if os.path.isfile(topology_file_path):
            base_name = os.path.basename(topology_file_path)
            destination = os.path.join(save_path, base_name)
            shutil.copyfile(topology_file_path, destination)
            topology_file_path = destination

        return structure_file_path, topology_file_path

    def save(self, asset_type, record_data, overwrite=False):
        # saving components to the Assets class is done by providing the metadata for 
        # that file to the Assets.save(type, record) method, the information for 
        # that file is written into the local_index file
        # requires a name
        # requires a paths

        local_asset = deepcopy(record_data)
        asset_name = local_asset["name"]

        if not overwrite and self.find(asset_type, name=asset_name):
            raise ValueError(f"Asset with he name {asset_name} is already present")
        
        if not local_asset.get("paths"):
            raise ValueError(f"Nothing to save for asset {asset_name}")

        # TODO rework only to check that they're in the right place, but actual copying 
        # is done in FM, and usualyl through two method .load_from_assets() .save_to_assets()
        new_paths = []
        for path in local_asset["paths"]:
            new_path = os.path.join(self.local_assets_path, asset_type, asset_name, 
                                    os.path.basename(path))
            shutil.copyfile(path, new_path)
            new_paths.append(new_path)

        local_asset["paths"] = new_paths

        Assets.add_item_to_index(asset_type, local_asset)

        return local_asset