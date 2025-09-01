import pytest
import numpy as np
from numpy.testing import assert_allclose

from shapes.basics.globals import TINY
# from shapes.basics.defaults import Defaults
# from shapes.basics.input import InputParser
from shapes.ioports.ioframe import CellParameters, DCDFrame

@pytest.fixture
def dcdFrame() -> DCDFrame:  # .CellParameters:
    cdict = {
            'a': 10.1,
            'b': 5.24,
            'c': 7.345,
            'alpha': 90.0,
            'beta': 90.0,
            'gamma': 90.0,
            'time': 0.0,
            }
    coord = np.array([[0.0, 0.0, 0.0]])
    frame = DCDFrame(cell_parameters = CellParameters().from_dict(cdict),
                     coordinates = coord
                     )
    return frame

def test_cell_ortho(dcdFrame: DCDFrame) -> None:
    cpars = dcdFrame.cell_params
    cdict = cpars.to_dict()
    cmatrix = cpars.convert_to_matrix()

    cparsT = CellParameters()
    cparsT.populate_from_matrix(cmatrix, check_ortho=True)
    cdictT = cparsT.to_dict()

    assert cdictT == cdict

    cmtrxT = cparsT.convert_to_matrix()

    assert_allclose(cmtrxT, cmatrix, rtol=1e-8, atol=TINY)


def test_cell_60degs(dcdFrame: DCDFrame) -> None:
    cpars = dcdFrame.cell_params
    cpars.alpha = 60.0 # degrees
    cpars.beta = 60.0
    cpars.gamma = 60.0
    cdict = cpars.to_dict()
    cmatrix = cpars.convert_to_matrix()

    cparsT = CellParameters()
    cparsT.populate_from_matrix(cmatrix)
    cdictT = cparsT.to_dict()

    assert cdictT == cdict

    cmtrxT = cparsT.convert_to_matrix()

    assert_allclose(cmtrxT, cmatrix, rtol=1e-8, atol=TINY)

