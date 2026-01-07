from shapes.project.project import Project
from shapes.project.core import Component, Ion, Lipid, Surfactant
from shapes.project.sample_model import SampleModel
from shapes.project.structure import (StructureFactory, Ring, Ball, Rod, Vesicle, 
                                      Monolayer, Bilayer, Lattice)
from shapes.project.assets import Assets


from shapes.project.files import SystemFileManager

AVAILABLE_ASSETS = SystemFileManager().available_assets
AVAILABLE_STRUCTURES = StructureFactory().available_structures
clean_temp = SystemFileManager().clean_temp