Shapespyer APIs for manipulating binary trajectory files (.dcd)
===============================================================

Follow the Shapespyer installation instructions: `https://simnavi.gitlab.io/shapespyer.io/installation.html <https://simnavi.gitlab.io/shapespyer.io/installation.html>`__

What is a trajectory?
---------------------

**Simulation trajectory** is a set of configurations, also known as *frames* or *snapshots*, collected in the course of a molecular simulation. Thus, an MD trajectory stores the evolution of particle positions in a molecular system over time, with a fixed time step between frames.

Code Structure
~~~~~~~~~~~~~~

The core of the trajectory handling lies within the ``shapes.ioports`` subpackage:

Trajectoies
^^^^^^^^^^^

1. ``shapes.ioports.iofiles.ioFile``: This class serves as an abstract base class for general file input/output operations. It provides common methods for opening, closing, and checking file status.

2. ``shapes.ioports.iotraj.Trajectory``: This abstract base class inherits from ``ioFile`` and defines the interface for all trajectory types. It outlines methods for reading, writing, and storing trajectory data (frames, number of atoms, etc.).

3. ``shapes.ioports.iotraj.DCDTrajectory``: This class implements the ``Trajectory`` interface specifically for handling DCD trajectories. It provides methods to parse and write DCD files, including header information, cell parameters, and atom coordinates.

4. ``shapes.ioports.iotraj.Trajectory.register_trajectory_type``: This is a class method decorator used to add new trajectory types. It allows you to easily extend the system to support other trajectory file formats. For example, it is used to register the ``.dcd`` file extension with its respective class.

5. ``shapes.ioports.iotraj.Trajectory.from_file``: This class method acts as a factory. Based on the file extension, it creates an instance of the appropriate trajectory class (e.g., ``DCDTrajectory`` for ``.dcd``).

Frames
^^^^^^

1. ``shapes.ioports.ioframe.CellParameters``: This data class stores the cell parameters of a frame. It holds information about the lengths and angles of the box.

2. ``shapes.ioports.ioframe.Frame``: This abstract base class defines the interface for all frame types. It outlines methods for handling coordinates, cell parameters, and frame metadata.

3. ``shapes.ioports.ioframe.DCDFrame``: This class implements the ``Frame`` interface specifically for handling DCD frames. It provides methods to read and write DCD frame data, including cell parameters and coordinates.

4. ``shapes.ioports.ioframe.Frame.register_frame_type``: This is a class method decorator used to add new frame types. It allows you to easily extend the system to support other frame file formats. For example, it is used to register the ``.dcd`` file extension with the ``DCDFrame`` class.

5. ``shapes.ioports.ioframe.Frame.from_coordinates``: This class method acts as a factory. Based on the frame type, it creates an instance of the appropriate frame class (e.g., ``DCDFrame`` for ``.dcd``).

The frame workflow:
~~~~~~~~~~~~~~~~~~~

1. **Initialisation:** You can create a ``Frame`` object by manually creating an instance of a specific frame class (``DCDFrame(...)``).

2. **Accessing Frame Data:** You can access the frame information through properties like ``cell_params`` and ``coordinates``. These properties provide a structured way to interact with the frame data.

3. **Modifying the Frame:** You can modify the frame by directly manipulating the underlying data structures (e.g., ``_cell_params`` and ``_coordinates``).

Inheritance and Relationships
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- ``DCDFrame`` inherits from ``Frame``.

- ``Frame`` uses ``CellParameters`` to store cell data.

- ``Trajectory`` is a class that stores a list of ``Frames``

**Diagram of Relationships:**

.. image:: images/traj.png
   :alt: image.png

DCD trajectories (NAMD)
-----------------------

This tutorial focuses on DCD (Dynamical Cartesian Coordinates) files, a common format used in molecular dynamics simulations.

DCD File Structure
~~~~~~~~~~~~~~~~~~

DCD files are binary Fortran-generated files with the following internal structure.

.. code-block:: text

   HDR     NSET    ISTRT   NSAVC   5-ZEROS NATOM-NFREAT    DELTA   9-ZEROS
   `CORD'  #files  step 1  step    zeroes  (zero)          timestep  (zeroes)
                           interval
   C*4     INT     INT     INT     5INT    INT             DOUBLE  9INT
   ==========================================================================
   NTITLE          TITLE
   INT (=2)        C*MAXTITL
                   (=32)
   ==========================================================================
   NATOM
   #atoms
   INT
   ==========================================================================
   X(I), I=1,NATOM         (DOUBLE)
   Y(I), I=1,NATOM         
   Z(I), I=1,NATOM         
   ==========================================================================

- `https://www.ks.uiuc.edu/Research/vmd/plugins/molfile/dcdplugin.html <https://www.ks.uiuc.edu/Research/vmd/plugins/molfile/dcdplugin.html>`__

**Header** (found only once, in the beginning of the file)

- HDR (Header): The 'CORD' identifier marks the file as a DCD.

- NSET: The total number of frames in the trajectory.

- ISTRT: The number of MD steps between consecutive frames

- NATOM-NFREAT: The number of atoms in the system

- DELTA: The time step used in simulation

- NTITLE: The number of title lines

- TITLE: Description of the system

**Frame** (repeated section - atom coordinates stored with the frequency specified in the header)

- NATOM: The number of atoms in the system again.

- X(i), Y(i), Z(i): The coordinates of each atom

For every frame in the system the X, Y, and Z coordinates of every atom are stored. In the case of an NpT simulation with varying cell dimensions, the cell paramaters record can precede the atom coordinates.

A full technical description of the file type is below: `https://www.ks.uiuc.edu/Research/namd/2.9/ug/node11.html#:~:text=The%20DCD%20files%20are%20single,reformat%20these%20files%20if%20needed <https://www.ks.uiuc.edu/Research/namd/2.9/ug/node11.html#:~:text=The%20DCD%20files%20are%20single,reformat%20these%20files%20if%20needed>`__. `https://github.com/priimak/scala-data/blob/master/NAMD-DCD-File-Format.md <https://github.com/priimak/scala-data/blob/master/NAMD-DCD-File-Format.md>`__

----

We start with the imports needed for the code below to work:

.. code-block:: ipython3

   from pathlib import Path
   import json
   from pprint import pprint
   import copy
   import numpy as np

   from shapes.ioports.iotraj import DCDTrajectory, Trajectory
   from shapes.ioports.ioframe import Frame, DCDFrame, CellParameters
   from shapes.ioports.iogro import groFile

   from shapes.stage.protomoleculeset import *

.. code-block:: ipython3

   dcd_file = "sds_and_water.dcd"
   gro_file = "sds_and_water.gro"
   pdb_file = "sds_and_water.pdb"
   itp_file = "SDS-charm36-martini.itp"
   map_file = "SDS-charm36-martini.map"
   output_dir = Path('out')
   input_dir = Path('inp')

Reading Trajectory Files
------------------------

Reading a DCD File
------------------

A DCD file can be read using the ``Trajectory`` class. The ``Trajectory.from_file()`` method automatically determines the file type based on the file extension. This method reads the entire trajectory file (in this case, "inp/traj.dcd") and stores its data within a ``DCDTrajectory`` object.

Data Structure
~~~~~~~~~~~~~~

- **Trajectory**: The top-level container

  - Contains multiple Frame objects

  - Each Frame contains:

    - One CellParameters object (unit cell information)

    - One NumPy array of coordinates (atomic positions)

  - Relationship: 1 Trajectory → Many Frames

Cell Parameters
~~~~~~~~~~~~~~~

The CellParameters object stores:

- Cell lengths: a, b, c

- Cell angles: α, β, γ

Data Flow
~~~~~~~~~

1. Trajectory reads DCD file

2. Binary data is parsed into Frame objects

3. Each Frame stores:

   - Cell parameters in CellParameters object

   - Atomic coordinates in NumPy array

4. Frames can be accessed via Trajectory methods / attrubutes

Reading Process
~~~~~~~~~~~~~~~

1. File extension detection (``.dcd``)

2. Header parsing:

   - Metadata

   - Titles

   - Atom count

3. Frame-by-frame loading into memory

4. Storage as Frame objects containing:

   - Coordinates

   - Cell parameters

.. code-block:: ipython3

   # Method 1: Using from_file factory method (recommended)
   print("DCD reading method 1")
   trajectory = Trajectory.from_file("inp/traj.dcd", mode="r")

   # Method 2: Using DCDTrajectory directly
   print("DCD reading method 2")
   trajectory = DCDTrajectory("inp/traj.dcd", mode="r")

.. code-block:: text

   DCD reading method 1

   ==============
     DCD header
   --------------
   dcd type     = CORD
   dcd # frames = 102 (3920 bytes each)
   dcd 1st step = 0
   dcd # stride = 1
   dcd fin step = 102
   dcd # steps  = 0 101
   dcd timestep = 1.0 -> 1.0
   --------------
   dcd var cell = 2  (1 = CHARMM unit cell blocks present)
   --------------
   dcd # titles = 2
   dcd title  1 = 'DCD file created by IOTraj                                                      '
   dcd title  2 = 'Generated by DCDTrajectory class                                                '
   creator vers = 410 (> 0 for CHARMM 22+ or NAMD 2.5+)
   --------------
   total atoms  = 320
   fixed atoms  = 0
   ==============

   DCD reading method 2

   ==============
     DCD header
   --------------
   dcd type     = CORD
   dcd # frames = 102 (3920 bytes each)
   dcd 1st step = 0
   dcd # stride = 1
   dcd fin step = 102
   dcd # steps  = 0 101
   dcd timestep = 1.0 -> 1.0
   --------------
   dcd var cell = 2  (1 = CHARMM unit cell blocks present)
   --------------
   dcd # titles = 2
   dcd title  1 = 'DCD file created by IOTraj                                                      '
   dcd title  2 = 'Generated by DCDTrajectory class                                                '
   creator vers = 410 (> 0 for CHARMM 22+ or NAMD 2.5+)
   --------------
   total atoms  = 320
   fixed atoms  = 0
   ==============

Frame Access and Iteration
--------------------------

.. code-block:: ipython3

   frame = trajectory.get_frame(0)  # Get first frame

   cell_params = frame.cell_params
   coordinates = frame.coordinates  # Shape: (num_atoms, 3)

   print(f"Unit cell: a={cell_params.a}, b={cell_params.b}, c={cell_params.c}")
   print(f"Angles: α={cell_params.alpha}, β={cell_params.beta}, γ={cell_params.gamma}")

   print(len(trajectory.frames))
   frame_5 = trajectory[4]
   print("Frame 5 volume:", frame_5.get_volume())

   frames_1_to_3 = trajectory[0:3]
   print(f"1st-3rd frames ({len(frames_1_to_3)} frames)")

   total_atoms = 0
   for i, (cell_params, coords) in enumerate(trajectory):
       total_atoms += coords.shape[0]
       if i == 0:
           print(f"First iteration coordinates shape: {coords.shape}")
   print(f"Total atoms processed: {total_atoms}")

.. code-block:: text

   Unit cell: a=66.31110382080078, b=66.31110382080078, c=66.31110382080078
   Angles: α=90.0, β=90.0, γ=90.0
   102
   Frame 5 volume: 291318.70236272016
   1st-3rd frames (3 frames)
   First iteration coordinates shape: (320, 3)
   Total atoms processed: 32640

Explanation of the output
~~~~~~~~~~~~~~~~~~~~~~~~~

Frame Access and Properties
^^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``trajectory.get_frame(0)`` or ``traj[0]``: Gets the first frame of the trajectory

- Each frame contains:

  - ``coordinates``: A NumPy array of shape (num_atoms, 3) containing x,y,z positions

  - ``cell_params``: An object containing unit cell information

Cell Parameters
^^^^^^^^^^^^^^^

Each frame's ``cell_params`` object contains:

- Length parameters:

  - ``a``: Length of the a vector

  - ``b``: Length of the b vector

  - ``c``: Length of the c vector

- Angle parameters (in degrees):

  - ``alpha``: Angle between b and c vectors

  - ``beta``: Angle between a and c vectors

  - ``gamma``: Angle between a and b vectors

Trajectory Operations
^^^^^^^^^^^^^^^^^^^^^

- Frame counting: ``len(traj.frames)`` returns the total number of frames

- Single frame access: ``traj[4]`` gets the 5th frame (0-based indexing)

- Frame slicing: ``traj[0:3]`` gets frames 1-3 (returns a list of frames)

- Volume calculation: ``frame.get_volume()`` calculates the cell volume

Iteration
^^^^^^^^^

The trajectory object can be iterated over, getting a tuple of (cell_params, coordinates) for each frame:

.. code-block:: text

   for cell_params, coords in trajectory:
       # Process each frame's data

Each iteration provides:

- ``cell_params``: Unit cell parameters for that frame

- ``coords``: NumPy array of atomic coordinates (shape: num_atoms × 3)

The example code tracks total atoms processed by summing the first dimension of the coordinates array (``coords.shape[0]``) across all frames.

Trajectory Statistics
---------------------

The get_volume_statistics() method provides an overview of the simulation box about the trajectoary.

To quickly and easily view this infrmoation the print_statistics() can be called and it will output the following:

- Number of Frames: Provides the total number of frames in the trajectory.

- Number of Atoms: Indicates the size of the simulated system.

- Volume Statistics: Presents the mean, standard deviation, minimum, and maximum volumes, offering a quick overview of volume characteristics.

Creating and Writing DCD Files
------------------------------

As a trajectory is made up of a series of frames. To create a trajectory frames need to be made.

The trajactory class provides a from_coordinates() method which take in a CellParameter object and coordinates data (NumPy array of atomic coordinates (shape: num_atoms × 3))

The code below will create a trajectory with 5 frames of 50 atoms, each with random coordinates.

.. code-block:: ipython3

   num_atoms = 50
   frames = []

   for i in range(5):
       # Create cell parameters with varying volumes
       cell = CellParameters(
           a=20.0 + i, b=20.0, c=20.0,
           alpha=90.0, beta=90.0, gamma=90.0
       )

       # Generate random coordinates
       coords = np.random.rand(num_atoms, 3) * 20.0
       frames.append(Frame.from_coordinates(cell, coords))

   # Create new trajectory
   new_traj = DCDTrajectory("out/new_trajectory.dcd", mode='w')
   new_traj.write(frames)
   print("\nSuccessfully wrote 5 frames to new_trajectory.dcd")

.. code-block:: text

   Successfully wrote 5 frames to new_trajectory.dcd

Frames
------

This section will talk in more detail about the structure of the frame class.

As mentioned above, the frame class consists of two things:

1. Cell Parameters

2. Cell Coordidnates

.. code-block:: ipython3

   cell = CellParameters(
       a=10.0, b=15.0, c=20.0,
       alpha=90.0, beta=90.0, gamma=90.0
   )
   try:
       cell.validate()
       print("Cell parameters are valid!")
   except ValueError as e:
       print(f"Invalid cell parameters: {str(e)}")

   # Convert to dictionary and back
   cell_dict = cell.to_dict()
   print("\nCell parameters as dictionary:", cell_dict)

   restored_cell = CellParameters.from_dict(cell_dict)
   print("Restored cell parameters:", restored_cell)

   num_atoms = 100
   coordinates = np.random.rand(num_atoms, 3) * 10.0

   # Create frame using factory method
   frame1 = Frame.from_coordinates(
       cell_parameters=cell,
       coordinates=coordinates,
       frame_type='.dcd'
   )

   # Create frame using DCD
   frame2 = DCDFrame.from_coordinates(
       cell_parameters=cell,
       coordinates=coordinates
   )

   print("\nFrame created successfully!")
   print(f"Frame contains {len(frame1.coordinates)} atoms")
   print(f"Frame volume: {frame1.get_volume():.2f}")

   print(frame1)
   print(frame2)

.. code-block:: text

   Cell parameters are valid!

   Cell parameters as dictionary: {'a': 10.0, 'b': 15.0, 'c': 20.0, 'alpha': 90.0, 'beta': 90.0, 'gamma': 90.0, 'stime': 0.0}
   Restored cell parameters: 
   CellParameters(a = 10.0, b = 15.0, c = 20.0; alpha = 90.0, beta  = 90.0, gamma = 90.0; stime = 0.0; populated = True)

   Frame created successfully!
   Frame contains 100 atoms
   Frame volume: 3000.00
   DCDFrame(atoms=100, volume=3000.00)
   DCDFrame(atoms=100, volume=3000.00)

Frame Analysis
--------------

Like the Trajectory get get_volume_statistics(), a frame provides a get_coordinate_bounds() which will output the min and max bounds of the frame. The output of this will be a dictonary.

.. code-block:: ipython3

   frame.get_coordinate_bounds()

.. code-block:: text

   {'x_min': 6.586606502532959,
    'y_min': 12.498292922973633,
    'z_min': 10.141603469848633,
    'x_max': 57.19835662841797,
    'y_max': 55.658363342285156,
    'z_max': 56.075035095214844}

Modifying a frame (Shifting cells)
----------------------------------

The code below will shift all the atoms in a from by the vector ``shift_vector``, and to verify that each atom has been shifted the ``get_coodinate_bounds()`` method is used on the x axis.

.. code-block:: ipython3

   shift_vector = np.array([5.0, 0.0, -2.0])
   shifted_coords = frame1.coordinates + shift_vector

   shifted_frame = Frame.from_coordinates(
       cell_parameters=cell,
       coordinates=shifted_coords,
       frame_type='.dcd'
   )

   original_bounds = frame1.get_coordinate_bounds()
   shifted_bounds = shifted_frame.get_coordinate_bounds()

   print("\nOriginal X bounds:", original_bounds['x_min'], "to", original_bounds['x_max'])
   print("Shifted X bounds:", shifted_bounds['x_min'], "to", shifted_bounds['x_max'])

.. code-block:: text

   Original X bounds: 0.015896166743537554 to 9.787023887668287
   Shifted X bounds: 5.015896166743538 to 14.787023887668287

Visualisation using Matplotlib
------------------------------

.. code-block:: ipython3

   import matplotlib.pyplot as plt
   from mpl_toolkits.mplot3d import Axes3D

   print("Orignal Frame")
   coords = frame1.coordinates
   fig = plt.figure()
   ax = fig.add_subplot(111, projection='3d')
   ax.scatter(coords[:,0], coords[:,1], coords[:,2])
   plt.show()

   print("Shifted Frame")
   frame = shifted_frame
   coords = frame.coordinates
   fig = plt.figure()
   ax = fig.add_subplot(111, projection='3d')
   ax.scatter(coords[:,0], coords[:,1], coords[:,2])
   plt.show()

.. code-block:: text

   Orignal Frame

.. image:: images/API_Trajectories_output_01.png
   :alt: No description has been provided for this image

.. code-block:: text

   Shifted Frame

.. image:: images/API_Trajectories_output_02.png
   :alt: No description has been provided for this image
