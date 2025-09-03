# import pytest

# from shapes.basics.defaults import Defaults
# from shapes.basics.input import InputParser
from shapes.ioports.ioframe import CellParameters, DCDFrame

#@pytest.fixture
#def cell() -> CellParameters:

cdict = {
        'a': 10.0,
        'b': 10.0,
        'c': 10.0,
        'alpha': 90.0,
        'beta': 90.0,
        'gamma': 90.0,
        'stime': 0.0,
        }

cpars = CellParameters().from_dict(cdict)
cmatrix = cpars.to_matrix()

cparsT = CellParameters()
cparsT.from_matrix(cmatrix)
cdictT = cparsT.to_dict()
if cdictT != cdict:
    print(f"WARNING: The cells are not equal: cpars(1) = {cpars} "
          f"=?= {cparsT} = cpars (2) - TEST FAILED")
else:
    print(f"The cell conversion TEST PASSED")

#exit(0)