from shapes.project.project import Project
from shapes.project.core import Component, Ion, Lipid, Surfactant
from shapes.project.sample_model import SampleModel
from shapes.project.structure import StructureFactory
from shapes.project.structure import RingStructure as Ring
from shapes.project.structure import BallStructure as Ball
from shapes.project.structure import VesicleStructure as Vesicle
from shapes.project.structure import RodStructure as Rod
from shapes.project.structure import MonolayerStructure as Monolayer
from shapes.project.structure import BilayerStructure as Bilayer
from shapes.project.structure import LatticeStructure as Lattice
from shapes.project.assets_lib import AssetsLib


from shapes.project.files import AppFileManager

def show_available_assets():
    for asset_name, values in AppFileManager().available_assets.items():
        print(f"{asset_name}: {values}")

def show_available_structures():
    print(StructureFactory().available_structures)

def clean_temp():
    return AppFileManager().clean_temp()