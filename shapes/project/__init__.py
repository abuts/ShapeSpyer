from shapes.project.project import Project
from shapes.project.core import Component, Ion, Lipid, Surfactant
from shapes.project.sample_model import SampleModel
from shapes.project.structure import (StructureFactory, Ring, Ball, Rod, Vesicle, 
                                      Monolayer, Bilayer, Lattice)
from shapes.project.assets import Assets


from shapes.project.files import SystemFileManager

def show_available_assets():
    for asset_name, values in SystemFileManager().available_assets.items():
        print(f"{asset_name}: {values}")

def show_available_structures():
    print(StructureFactory().available_structures)

def clean_temp():
    return SystemFileManager().clean_temp()