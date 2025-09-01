"""
.. module:: ioframe
   :platform: Linux - tested, Windows (WSL Ubuntu) - NOT TESTED
   :synopsis: Trajectory and Frame classes for molecular dynamics data handling

.. moduleauthor:: Saul Beck <saul.beck[@]stfc.ac.uk>

The module contains classes Frame(ABC) and DCDFrame 
"""

# This software is provided under The Modified BSD-3-Clause License (Consistent with Python 3 licenses).
# Refer to and abide by the Copyright detailed in LICENSE file found in the root directory of the library!

##################################################
#                                                #
#  Shapespyer - soft matter structure generator  #
#                                                #
#  Author: Dr Andrey Brukhno (c) 2020 - 2025     #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#                                                #
#  Contrib: MSci Saul Beck (c) 2024              #
#          Daresbury Laboratory, SCD, STFC/UKRI  #
#          (DCD file IO and relevant tests)      #
#                                                #
##################################################


from abc import ABC, abstractmethod
from shapes.basics.globals import TINY, Rad2Degs, Degs2Rad
from shapes.basics.functions import pbc_dim
from shapes.stage.protovector import Vec3
from dataclasses import dataclass
from typing import Dict, Any, Union, Type, List, Optional
import numpy as np


@dataclass
class CellParameters:
    """Container for cell parameters.

    Parameters
    ----------
    a : float
        Length of first cell vector
    b : float
        Length of second cell vector
    c : float
        Length of third cell vector
    alpha : float
        Angle between b and c vectors (degrees)
    beta : float
        Angle between a and c vectors (degrees)
    gamma : float
        Angle between a and b vectors (degrees)
    time : float
        Time of current frame (frame number for DCD, in ps in DL_POLY,
        in DPD time units for DL_MESO_DPD)
    populated : bool
        Flag indicating if CellParameters object has been populated {False*}
    """
    a: float = 0.0
    b: float = 0.0
    c: float = 0.0
    alpha: float = 0.0
    beta: float = 0.0
    gamma: float = 0.0
    time: float = 0.0
    populated = False

    def validate(self, be_verbose: bool = False) -> None:
        """
        Validate cell parameters.

        Raises
        ------
        ValueError
            If any parameters are invalid
        """

        # Cell lengths must be positive
        if any(param <= 0.0 for param in [self.a, self.b, self.c]):
            raise ValueError("Cell lengths must be positive.")

        # Angles must be between 0 and 180 degrees
        if any(not 0.0 <= angle <= 180.0 for angle in [self.alpha, self.beta, self.gamma]):
            raise ValueError("Angles must be between 0 and 180 degrees.")

        if self.time < 0.0:
            raise ValueError("Cell time must be positive.")

        if not self.populated:
            self.populated = True
            if be_verbose:
                print(f"CellParameters.validate(): Populated as {self}")
            return

    def populate_from_matrix(self,
                             cell_matrix: np.ndarray,
                             check_ortho: bool = False
                             ) -> None:
        if self.populated:
            print(f"\nWARNING: resetting cell parameters from matrix!")

        # assume 1D matrix of 9 or 10 floats
        cm = cell_matrix
        if isinstance(cell_matrix, list):
            mtrx = [ np.array(vec) for vec in cell_matrix ]
            cm = np.array(mtrx).flatten()
        # if len(cell_matrix) < 4:
        #     cm = cell_matrix.flatten()

        # calculate cell dimensions
        ca = np.sqrt(cm[0]**2 + cm[1]**2 + cm[2]** 2)
        cb = np.sqrt(cm[3]**2 + cm[4]**2 + cm[5]** 2)
        cc = np.sqrt(cm[6]**2 + cm[7]**2 + cm[8]** 2)

        # calculate cosines of the cell angles
        calpha = (cm[0] * cm[3] + cm[1] * cm[4] + cm[2] * cm[5]) / (ca * cb)
        cbeta  = (cm[0] * cm[6] + cm[1] * cm[7] + cm[2] * cm[8]) / (ca * cc)
        cgamma = (cm[3] * cm[6] + cm[4] * cm[7] + cm[5] * cm[8]) / (cb * cc)

        # populate cell parameters
        self.a = ca
        self.b = cb
        self.c = cc
        self.alpha = Rad2Degs * np.acos(calpha)
        self.beta  = Rad2Degs * np.acos(cbeta)
        self.gamma = Rad2Degs * np.acos(cgamma)
        self.time = 0.0
        if len(cm) == 10:
            self.time = cm[9]
        self.populated = True

        if check_ortho:
            # calculate cross products of the cell vectors
            axb1 = cm[1] * cm[5] - cm[2] * cm[4]
            axb2 = cm[2] * cm[3] - cm[0] * cm[5]
            axb3 = cm[0] * cm[4] - cm[1] * cm[3]
            bxc1 = cm[4] * cm[8] - cm[5] * cm[7]
            bxc2 = cm[5] * cm[6] - cm[3] * cm[8]
            bxc3 = cm[3] * cm[7] - cm[4] * cm[6]
            cxa1 = cm[7] * cm[2] - cm[8] * cm[1]
            cxa2 = cm[8] * cm[0] - cm[6] * cm[2]
            cxa3 = cm[6] * cm[1] - cm[7] * cm[0]

            # calculate the cell volume
            cvol = abs(cm[0] * bxc1 + cm[1] * bxc2 + cm[2] * bxc3)

            # check for orthogonality of the cell vectors
            cabc = self.a * self.b * self.c
            if abs(cabc - cvol) > TINY:
                print(f"\nNOTE: The cell is not orthorhombic: abc = {cabc} "
                      f"=?= {cvol} (cell volume)")

    def convert_to_matrix(self) -> np.ndarray:
        # AB: getting the cell matrix from the cell dimensions and angles
        # in the triclinic space group P1.

        if not self.populated:
            raise ValueError(f"\nERROR: The cell has not been populated yet!")
            #return None

        # cell_pars = self.cell_params
        a = self.a  # cell_pars.a
        b = self.b  # cell_pars.b
        c = self.c  # cell_pars.c
        alpha = self.alpha * Degs2Rad  # cell_pars.alpha
        beta  = self.beta  * Degs2Rad   # cell_pars.beta
        gamma = self.gamma * Degs2Rad  # cell_pars.gamma
        sa = np.sin(alpha)
        ca = np.cos(alpha)
        sb = np.sin(beta)
        cb = np.cos(beta)
        sg = np.sin(gamma)
        cg = np.cos(gamma)
        abg = (ca - cg * cb) / sg
        avec = Vec3(a, 0.0, 0.0)
        bvec = Vec3( b * cg, b * sg, 0.0 )
        cvec = Vec3( c * cb, c * abg, c * np.sqrt(sb**2 - abg**2) )
        print(f"\nThe cell converted to matrix -> {[avec, bvec, cvec]}")
        return [avec, bvec, cvec]

    def get_dimensions(self):
        return (self.a, self.b, self.c)

    def get_angles(self):
        return (self.alpha, self.beta, self.gamma)

    def is_rectangular(self):
        angles = self.get_angles()
        orthos = (90.0, 90.0, 90.0)
        return all(np.isclose(angles, orthos, atol=TINY))

    def get_time(self):
        return self.time

    def to_dict(self) -> Dict[str, float]:
        """
        Convert to dictionary representation.
        
        Returns
        -------
        Dict[str, float]
            Dictionary containing cell parameters
        """
        return {
            'a': float(round(self.a, 10)),
            'b': float(round(self.b, 10)),
            'c': float(round(self.c, 10)),
            'alpha': float(round(self.alpha, 10)),
            'beta': float(round(self.beta, 10)),
            'gamma': float(round(self.gamma, 10)),
            'time': float(round(self.time, 10)),
        }

    @classmethod
    def from_dict(cls, data: Dict[str, float] = None) -> 'CellParameters':
        """
        Create from dictionary representation.
        
        Parameters
        ----------
        data : Dict[str, float]
            Dictionary containing cell parameters
            
        Returns
        -------
        CellParameters
            New cell parameters instance
        """
        cell = cls(**data)
        cell.populated = cell is not None
        return cell  #cls(**data)

# end of CellParameters


class Frame(ABC):
    """
    Abstract base class for trajectory frames.

    This class defines the interface that specific frame implementations must follow.
    The interface includes methods for handling coordinates, cell parameters, and frame metadata.
    """

    _frame_types = {}  # Registry for frame implementations

    @classmethod
    def register_frame_type(cls, extension: str):
        """
        Decorator to register frame implementations.

        Parameters
        ----------
        extension : str
            File extension to associate with this frame type
        """
        def decorator(frame_class: Type['Frame']):
            cls._frame_types[extension.lower()] = frame_class
            return frame_class
        return decorator

    @classmethod
    def from_coordinates(cls,
        cell_parameters: CellParameters,
        coordinates: np.ndarray,
        frame_type: Optional[str] = None
        ) -> 'Frame':
        """
        Factory method to create frames from coordinates.

        Parameters
        ----------
        cell_parameters : CellParameters
            Unit cell parameters
        coordinates : np.ndarray
            Atomic coordinates (Nx3/Nx6/Nx9 array)
        frame_type : Optional[str]
            Frame type to create (e.g., '.dcd'). If None, uses default.

        Returns
        -------
        Frame object
            Frame instance of appropriate type

        Raises
        ------
        ValueError
            If frame type not supported or coordinates invalid
        """
        # Validate input
        if not isinstance(cell_parameters, CellParameters):
            raise ValueError("Cell_parameters must be a CellParameters instance.")

        if not isinstance(coordinates, np.ndarray):
            raise ValueError("Coordinates must be a numpy.ndarray.")

        if coordinates.ndim != 2 or coordinates.shape[1] != 3:
            raise ValueError("Coordinates must be an Nx3 numpy.ndarray.")

        # Determine frame class to use
        if frame_type is None:
            frame_class = cls._frame_types.get('default', DCDFrame)
        else:
            frame_class = cls._frame_types.get(frame_type.lower())
            if frame_class is None:
                supported = ", ".join(cls._frame_types.keys())
                raise ValueError(
                    f"Unsupported frame type: {frame_type}. "
                    f"Supported types are: {supported}."
                )
        return frame_class(cell_parameters, coordinates)

    @abstractmethod
    def __init__(self, cell_parameters: CellParameters, coordinates: np.ndarray):
        """
        Initialize frame.

        Parameters
        ----------
        cell_parameters : CellParameters
            Unit cell parameters
        coordinates : np.ndarray
            Atomic coordinates (Nx3/Nx6/Nx9 array)
        """
        pass

    @staticmethod
    def min_max_dims(frame_coordinates):
        cmins = Vec3(float('inf'), float('inf'), float('inf'))
        cmaxs = Vec3(float('-inf'), float('-inf'), float('-inf'))
        for fcoords in frame_coordinates:
            if cmins[0] > float(fcoords[0]): cmins[0] = float(fcoords[0])
            if cmaxs[0] < float(fcoords[0]): cmaxs[0] = float(fcoords[0])
            if cmins[1] > float(fcoords[1]): cmins[1] = float(fcoords[1])
            if cmaxs[1] < float(fcoords[1]): cmaxs[1] = float(fcoords[1])
            if cmins[2] > float(fcoords[2]): cmins[2] = float(fcoords[2])
            if cmaxs[2] < float(fcoords[2]): cmaxs[2] = float(fcoords[2])
        cdims = cmaxs - cmins
        # print(f"Max - Min coords => Bounds : {cmaxs} - {cmins} => {cdims}\n")
        return ( cmins, cmaxs, cdims )

    @staticmethod
    def min_max_zdim(frame_coordinates):
        zmin = float('inf')
        zmax = float('-inf')
        for fcoords in frame_coordinates:
            if zmin > float(fcoords[2]): zmin = float(fcoords[2])
            if zmax < float(fcoords[2]): zmax = float(fcoords[2])
        zdim = zmax - zmin
        # print(f"Max - Min coords => Bounds : {zmax} - {zmin} => {zdim}\n")
        return ( zmin, zmax, zdim )

    @property
    @abstractmethod
    def cell_params(self) -> CellParameters:
        """Get cell parameters."""
        pass

    @property
    @abstractmethod
    def coordinates(self) -> np.ndarray:
        """Get atomic coordinates."""
        pass

    @abstractmethod
    def get_volume(self) -> float:
        """
        Calculate unit cell volume.

        Returns
        -------
        float
            Cell volume
        """
        pass

    @abstractmethod
    def get_coordinate_bounds(self) -> Dict[str, float]:
        """
        Get coordinate bounds in each dimension.

        Returns
        -------
        Dict[str, float]
            Min/max coordinates in each dimension
        """
        pass

    @abstractmethod
    def print_frame_details(self) -> None:
        """Print detailed frame information."""
        pass

    @abstractmethod
    def to_dict(self) -> Dict[str, Any]:
        """
        Convert frame to dictionary representation.

        Returns
        -------
        Dict[str, Any]
            Dictionary representation of frame
        """
        pass

    @classmethod
    @abstractmethod
    def from_dict(cls, data: Dict[str, Any]) -> 'Frame':
        """
        Create frame from dictionary representation.

        Parameters
        ----------
        data : Dict[str, Any]
            Dictionary representation of frame

        Returns
        -------
        Frame
            New frame instance
        """
        pass

# end of Frame class


@Frame.register_frame_type(".dcd")
class DCDFrame(Frame):
    """DCD-specific frame implementation."""

    def __init__(self, cell_parameters: CellParameters, coordinates: np.ndarray):
        """
        Initialize DCD frame.

        Parameters
        ----------
        cell_parameters : CellParameters
            Unit cell parameters
        coordinates : np.ndarray
            Atomic coordinates (Nx3 array)

        Raises
        ------
        ValueError
            If input validation fails
        """
        # Validate cell parameters
        if not isinstance(cell_parameters, CellParameters):
            raise ValueError("Cell_parameters must be a CellParameters instance.")
        cell_parameters.validate()

        # Validate coordinates
        if not isinstance(coordinates, np.ndarray):
            raise ValueError("Coordinates must be a numpy.ndarray.")
        if coordinates.ndim != 2 or coordinates.shape[1] != 3:
            raise ValueError("Coordinates must be an Nx3 numpy.ndarray.")

        # Make a copy to prevent modification
        # AB: Actually WE WANT to be able to modify both cell and coordinates, if need be!
        # AB: Neither it is wise to unnecessarily duplicate large data sets
        # AB: One can always send a copy as an input parameter, if need be
        self._cell_params = cell_parameters # .copy()
        self._coordinates = coordinates  # .copy()

    @property
    def cell_params(self) -> CellParameters:
        """Get cell parameters."""
        return self._cell_params

    @cell_params.setter
    def cell_params(self,
                    cell_pars: CellParameters or
                               dict or list or
                               np.ndarray or Vec3 = None) -> None:
        """
        Set the unit cell parameters.
        """
        # print(f"Input cell_pars = {cell_pars}")
        if isinstance(cell_pars, CellParameters):
            self._cell_params = cell_pars
        elif isinstance(cell_pars, dict):
            self._cell_params = CellParameters.from_dict(cell_pars)
        elif(isinstance(cell_pars, list) or
             isinstance(cell_pars, np.ndarray)
            ):
            # print(f"Input cell_pars = {cell_pars} ({len(cell_pars)})")
            npars = len(cell_pars)
            # AB: do not use the last (7-th field in `CRYST` record from PDB)
            if npars > 6 and not isinstance(cell_pars[6],float):
                npars = 6
            self._cell_params.a = cell_pars[0]
            self._cell_params.b = cell_pars[1]
            self._cell_params.c = cell_pars[2]
            if npars == 3:
                self._cell_params.alpha = 90.0
                self._cell_params.beta  = 90.0
                self._cell_params.gamma = 90.0
                self._cell_params.time = 0.0
            elif npars == 6:
                self._cell_params.alpha = cell_pars[3]
                self._cell_params.beta  = cell_pars[4]
                self._cell_params.gamma = cell_pars[5]
                self._cell_params.time = 0.0
            elif npars == 7:
                self._cell_params.alpha = cell_pars[3]
                self._cell_params.beta = cell_pars[4]
                self._cell_params.gamma = cell_pars[5]
                self._cell_params.time = cell_pars[6]
            else:
                raise ValueError(f"CellParameters input length = {cell_pars}, "
                                 f"must have exactly 3 or 6 cell elements "
                                 f"and optionally time in the 7-th place.")
        elif isinstance(cell_pars, Vec3):
            self._cell_params.a = cell_pars[0]
            self._cell_params.b = cell_pars[1]
            self._cell_params.c = cell_pars[2]
            self._cell_params.alpha = 90.0
            self._cell_params.beta  = 90.0
            self._cell_params.gamma = 90.0
            self._cell_params.time = 0.0
        else:
            raise ValueError(f"CellParameters invalid input type = {type(cell_pars)}!"
                             f"Must be either dict, list, np.ndarray or Vec3 instance")
    # end of cell_params.setter()

    @property
    def coordinates(self) -> np.ndarray:
        """Get atomic coordinates."""
        # Return a copy to prevent modification
        # AB: Actually WE WANT to be able to modify coordinates, where necessary!
        return self._coordinates  # .copy()

    def get_volume(self) -> float:
        """
        Calculate the volume using the triclinic cell formula.
        
        Returns
        -------
        float
            Cell volume
        """
        if self._cell_params.populated:
            cp = self._cell_params
            volume = (
                    cp.a * cp.b * cp.c *
                    np.sqrt(
                        1
                        - np.cos(np.radians(cp.alpha)) ** 2
                        - np.cos(np.radians(cp.beta)) ** 2
                        - np.cos(np.radians(cp.gamma)) ** 2
                        + 2
                        * np.cos(np.radians(cp.alpha))
                        * np.cos(np.radians(cp.beta))
                        * np.cos(np.radians(cp.gamma))
                    )
            )
        else:
            volume = 0.0
            print("DCDFrame.get_volume(): Warning! CellParameters not populated yet.")
        return float(volume)  # Ensure float output

    def get_coordinate_bounds(self) -> Dict[str, float]:
        """
        Get coordinate bounds in each dimension.
        
        Returns
        -------
        Dict[str, float]
            Min/max coordinates in each dimension
        """
        coords_min = np.min(self._coordinates, axis=0)
        coords_max = np.max(self._coordinates, axis=0)
        return {
            'x_min': float(coords_min[0]),
            'y_min': float(coords_min[1]),
            'z_min': float(coords_min[2]),
            'x_max': float(coords_max[0]),
            'y_max': float(coords_max[1]),
            'z_max': float(coords_max[2])
        }

    def print_frame_details(self) -> None:
        """Print detailed frame information."""
        print("\n=== Frame Details ===")
        
        # Cell parameters
        cp = self._cell_params
        print("\nUnit Cell Parameters:")
        print(f"a = {cp.a:.3f}")
        print(f"b = {cp.b:.3f}")
        print(f"c = {cp.c:.3f}")
        print(f"α = {cp.alpha:.3f}")
        print(f"β = {cp.beta:.3f}")
        print(f"γ = {cp.gamma:.3f}")

        # Volume
        print(f"\nCell volume: {self.get_volume():.3f}")

        # Coordinate bounds
        bounds = self.get_coordinate_bounds()
        print("\nCoordinate Statistics:")
        print(f"X range: {bounds['x_min']:.3f} to {bounds['x_max']:.3f}")
        print(f"Y range: {bounds['y_min']:.3f} to {bounds['y_max']:.3f}")
        print(f"Z range: {bounds['z_min']:.3f} to {bounds['z_max']:.3f}")

        # Basic coordinate statistics
        print(f"\nNumber of atoms: {len(self._coordinates)}")

    def to_dict(self) -> Dict[str, Any]:
        """
        Convert frame to dictionary representation.
        
        Returns
        -------
        Dict[str, Any]
            Dictionary containing cell parameters and coordinates
        """
        return {
            'cell_params': self._cell_params.to_dict(),
            'coordinates': self._coordinates.tolist()
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> 'DCDFrame':
        """
        Create frame from dictionary representation.
        
        Parameters
        ----------
        data : Dict[str, Any]
            Dictionary containing cell parameters and coordinates

        Returns
        -------
        DCDFrame
            New frame instance
        """
        cell_params = CellParameters.from_dict(data['cell_params'])
        coordinates = np.array(data['coordinates'])
        return cls(cell_params, coordinates)

    def __repr__(self) -> str:
        """
        String representation of frame.
        
        Returns
        -------
        str
            Frame information
        """
        return (f"DCDFrame(atoms={len(self._coordinates)}, "
                f"volume={self.get_volume():.2f})")

# end of DCDFrame class


@Frame.register_frame_type('.dlm')
class DLMFrame(Frame):
    """DL_MESO HISTORY-specific frame implementation."""

    def __init__(self, cell_parameters: CellParameters, coordinates: np.ndarray):
        """
        Initialize DL_MESO HISTORY frame.

        Parameters
        ----------
        cell_parameters : CellParameters
            Unit cell parameters
        coordinates : np.ndarray
            Atomic coordinates (Nx3/Nx6/Nx9 array)

        Raises
        ------
        ValueError
            If input validation fails
        """
        # Validate cell parameters
        if not isinstance(cell_parameters, CellParameters):
            raise ValueError("Cell_parameters must be a CellParameters instance.")
        cell_parameters.validate()

        # Validate coordinates
        if not isinstance(coordinates, np.ndarray):
            raise ValueError("Coordinates must be a numpy.ndarray.")
        if coordinates.ndim != 2 or coordinates.shape[1]%3 != 0:
            raise ValueError("Coordinates must be an Nx3, Nx6 or Nx9 numpy.ndarray.")

        # AB: Actually WE WANT to be able to modify both cell and coordinates, if need be!
        # AB: Neither it is wise to unnecessarily duplicate large data sets
        # AB: One can always send a copy as an input parameter, if need be
        self._cell_params = cell_parameters
        self._coordinates = coordinates  # .copy()  # Make a copy to prevent modification

    @property
    def cell_params(self) -> CellParameters:
        """Get cell parameters."""
        return self._cell_params

    @property
    def coordinates(self) -> np.ndarray:
        """Get atomic coordinates."""
        # AB: Actually WE WANT to be able to modify both cell and coordinates, if need be!
        return self._coordinates  # .copy()  # Return a copy to prevent modification

    def get_volume(self) -> float:
        """
        Calculate the volume using the orthorhombic cell formula.

        Returns
        -------
        float
            Cell volume
        """
        cp = self._cell_params
        volume = (
                cp.a * cp.b * cp.c
        )
        return float(volume)  # Ensure float output

    def get_coordinate_bounds(self) -> Dict[str, float]:
        """
        Get coordinate bounds in each dimension.

        Returns
        -------
        Dict[str, float]
            Min/max coordinates in each dimension
        """
        coords_min = np.min(self._coordinates, axis=0)
        coords_max = np.max(self._coordinates, axis=0)
        return {
            'x_min': float(coords_min[0]),
            'y_min': float(coords_min[1]),
            'z_min': float(coords_min[2]),
            'x_max': float(coords_max[0]),
            'y_max': float(coords_max[1]),
            'z_max': float(coords_max[2])
        }

    def print_frame_details(self) -> None:
        """Print detailed frame information."""
        print("\n=== Frame Details ===")

        # Cell parameters
        cp = self._cell_params
        print(f"\nFrame time = {cp.time:.3f}")
        print("\nUnit Cell Parameters:")
        print(f"a = {cp.a:.3f}")
        print(f"b = {cp.b:.3f}")
        print(f"c = {cp.c:.3f}")
        print(f"α = {cp.alpha:.2f}")
        print(f"β = {cp.beta:.2f}")
        print(f"γ = {cp.gamma:.2f}")

        # Volume
        print(f"\nBox volume: {self.get_volume():.2f}")

        # Coordinate bounds
        bounds = self.get_coordinate_bounds()
        print("\nCoordinate Statistics:")
        print(f"X range: {bounds['x_min']:.3f} to {bounds['x_max']:.3f}")
        print(f"Y range: {bounds['y_min']:.3f} to {bounds['y_max']:.3f}")
        print(f"Z range: {bounds['z_min']:.3f} to {bounds['z_max']:.3f}")

        # Basic coordinate statistics
        print(f"\nNumber of atoms: {len(self._coordinates)}")

    def to_dict(self) -> Dict[str, Any]:
        """
        Convert frame to dictionary representation.

        Returns
        -------
        Dict[str, Any]
            Dictionary containing cell parameters and coordinates
        """
        return {
            'cell_params': self._cell_params.to_dict(),
            'coordinates': self._coordinates.tolist()
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> 'DLMFrame':
        """
        Create frame from dictionary representation.

        Parameters
        ----------
        data : Dict[str, Any]
            Dictionary containing cell parameters and coordinates

        Returns
        -------
        DLMFrame
            New frame instance
        """
        cell_params = CellParameters.from_dict(data['cell_params'])
        coordinates = np.array(data['coordinates'])
        return cls(cell_params, coordinates)

    def __repr__(self) -> str:
        """
        String representation of frame.

        Returns
        -------
        str
            Frame information
        """
        return (f"DLMFrame(atoms={len(self._coordinates)}, "
                f"volume={self.get_volume():.2f})")

# end of DLMFrame class


@Frame.register_frame_type('.dlp')
class DLPFrame(Frame):
    """DL_POLY HISTORY-specific frame implementation."""

    def __init__(self, cell_parameters: CellParameters, coordinates: np.ndarray):
        """
        Initialize DL_POLY HISTORY frame.

        Parameters
        ----------
        cell_parameters : CellParameters
            Unit cell parameters
        coordinates : np.ndarray
            Atomic coordinates (Nx3/Nx6/Nx9 array)

        Raises
        ------
        ValueError
            If input validation fails
        """
        # Validate cell parameters
        if not isinstance(cell_parameters, CellParameters):
            raise ValueError("Cell_parameters must be a CellParameters instance")
        cell_parameters.validate()

        # Validate coordinates
        if not isinstance(coordinates, np.ndarray):
            raise ValueError("Coordinates must be a numpy.ndarray")
        if coordinates.ndim != 2 or coordinates.shape[1]%3 != 0:
            raise ValueError("Coordinates must be an Nx3, Nx6 or Nx9 numpy.ndarray.")

        # AB: Actually WE WANT to be able to modify both cell and coordinates, if need be!
        # AB: Neither it is wise to unnecessarily duplicate large data sets
        # AB: One can always send a copy as an input parameter, if need be
        self._cell_params = cell_parameters
        self._coordinates = coordinates  # .copy()  # Make a copy to prevent modification

    @property
    def cell_params(self) -> CellParameters:
        """Get cell parameters."""
        return self._cell_params

    @property
    def coordinates(self) -> np.ndarray:
        """Get atomic coordinates."""
        # AB: Actually WE WANT to be able to modify both cell and coordinates, if need be!
        return self._coordinates  # .copy()  # Return a copy to prevent modification

    def get_volume(self) -> float:
        """
        Calculate the volume using the triclinic cell formula.

        Returns
        -------
        float
            Cell volume
        """
        cp = self._cell_params
        volume = (
                cp.a * cp.b * cp.c *
                np.sqrt(
                    1 - np.cos(np.radians(cp.alpha)) ** 2 -
                    np.cos(np.radians(cp.beta)) ** 2 -
                    np.cos(np.radians(cp.gamma)) ** 2 +
                    2 * np.cos(np.radians(cp.alpha)) *
                    np.cos(np.radians(cp.beta)) *
                    np.cos(np.radians(cp.gamma))
                )
        )
        return float(volume)  # Ensure float output

    def get_coordinate_bounds(self) -> Dict[str, float]:
        """
        Get coordinate bounds in each dimension.

        Returns
        -------
        Dict[str, float]
            Min/max coordinates in each dimension
        """
        coords_min = np.min(self._coordinates, axis=0)
        coords_max = np.max(self._coordinates, axis=0)
        return {
            'x_min': float(coords_min[0]),
            'y_min': float(coords_min[1]),
            'z_min': float(coords_min[2]),
            'x_max': float(coords_max[0]),
            'y_max': float(coords_max[1]),
            'z_max': float(coords_max[2])
        }

    def print_frame_details(self) -> None:
        """Print detailed frame information."""
        print("\n=== Frame Details ===")

        # Cell parameters
        cp = self._cell_params
        print("\nUnit Cell Parameters:")
        print(f"\nFrame time = {cp.time:.3f}")
        print(f"a = {cp.a:.3f}")
        print(f"b = {cp.b:.3f}")
        print(f"c = {cp.c:.3f}")
        print(f"α = {cp.alpha:.2f}")
        print(f"β = {cp.beta:.2f}")
        print(f"γ = {cp.gamma:.2f}")

        # Volume
        print(f"\nBox volume: {self.get_volume():.2f}")

        # Coordinate bounds
        bounds = self.get_coordinate_bounds()
        print("\nCoordinate Statistics:")
        print(f"X range: {bounds['x_min']:.3f} to {bounds['x_max']:.3f}")
        print(f"Y range: {bounds['y_min']:.3f} to {bounds['y_max']:.3f}")
        print(f"Z range: {bounds['z_min']:.3f} to {bounds['z_max']:.3f}")

        # Basic coordinate statistics
        print(f"\nNumber of atoms: {len(self._coordinates)}")

    def to_dict(self) -> Dict[str, Any]:
        """
        Convert frame to dictionary representation.

        Returns
        -------
        Dict[str, Any]
            Dictionary containing cell parameters and coordinates
        """
        return {
            'cell_params': self._cell_params.to_dict(),
            'coordinates': self._coordinates.tolist()
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> 'DCDFrame':
        """
        Create frame from dictionary representation.

        Parameters
        ----------
        data : Dict[str, Any]
            Dictionary containing cell parameters and coordinates

        Returns
        -------
        DCDFrame
            New frame instance
        """
        cell_params = CellParameters.from_dict(data['cell_params'])
        coordinates = np.array(data['coordinates'])
        return cls(cell_params, coordinates)

    def __repr__(self) -> str:
        """
        String representation of frame.

        Returns
        -------
        str
            Frame information
        """
        return (f"DLPFrame(atoms={len(self._coordinates)}, "
                f"volume={self.get_volume():.2f})")

# end of DLPFrame class
