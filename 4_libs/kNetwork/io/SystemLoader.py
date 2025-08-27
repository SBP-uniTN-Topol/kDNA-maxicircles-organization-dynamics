import numpy as np
import pandas as pd
import pickle as pkl
import warnings
from tqdm import tqdm
import os

def read_time_topo_coordinates(pickletrj):
    """
    Reads time, topology, and coordinates from a pickled trajectory file.
    Parameters:
    -----------
    pickletrj : str
        Path to the pickled trajectory file.
    Returns:
    --------
    tuple
        A tuple containing:
        - time (DataFrame): DataFrame containing time information.
        - topology (DataFrame): DataFrame containing topology information.
        - coordinates (DataFrame): DataFrame containing coordinates information.
    Raises:
    -------
    NotImplementedError
        If more than two non-uniform timesteps are detected in the trajectory.
    Warnings:
    ---------
    UserWarning
        If timesteps are not uniform, a warning is issued. If only two non-uniform timesteps are detected, 
        another warning is issued indicating that only the first part of the trajectory will be kept.
    """
    
    with open(pickletrj, "rb") as f:
        data = pkl.load(f)
        time = data["time"]
        coordinates = data["data"]
        topology = data["topology"]

    # Check for duplicated timesteps
    if time["timestep"].duplicated().any():
        warnings.warn("Warning: duplicated timesteps found. Duplicated timesteps and the relative coordinates will be removed.")
        time = time[~time["timestep"].duplicated()]
        coordinates = coordinates[coordinates.index.get_level_values("frame").isin(time.index.get_level_values("frame")) ]

    # Check if there is any gap in the timesteps
    dt = np.diff(time["timestep"])
    d2t = np.diff(dt, prepend=dt[0], append=dt[-1])
    ddt_mask = d2t != 0

    if np.unique(dt).shape[0] > 1:
        start_max_interval, end_max_interval = 0, 0
        start = 0

        for end in time[ddt_mask]["timestep"].values:
            if end - start > end_max_interval - start_max_interval:
                start_max_interval = start
                end_max_interval = end
            start = end
        
        warnings.warn(f"Warning: timesteps are not uniform. The longest subset is between timestep {start_max_interval} and {end_max_interval} ({100*(end_max_interval-start_max_interval)/time["timestep"].iloc[-1]:.0f}% of data) is kept.")
        max_interval_mask = (time["timestep"] >= start_max_interval) & (time["timestep"] <= end_max_interval)
        time = time[max_interval_mask]
        coordinates = coordinates[coordinates.index.get_level_values("frame").isin(time.index.get_level_values("frame")) ]

    return time, topology, coordinates





###################################
#        lammpsdump_reader        #
###################################
def lammpsdump_parser(file, show_pbar=False, max_frames=None):
    """
    Parse a LAMMPS dump with signature
    ```
        dump        1 all custom ${dumptime} ${name}.lammpstrj id mol type xu yu zu
        dump_modify 1 append yes sort id format line "%10d %6d %3d %12.6lf %12.6lf %12.6lf"
    ```
    file and converts it into three Pandas DataFrames:
        - `time` with columns `frame` and `timestep`
        - `data` with columns `frame`, `at_id`, `x`, `y`, `z`
        - `topology`: with columns `at_id`, `mol_id`, `type`
    
    The original version was called `lammpsdump_reader` and was written by Luca Tubiana.

    Args:
        file (str): The path to the LAMMPS dump file.
        show_pbar (bool, optional): Whether to show a progress bar during file reading. Defaults to False.
    Returns:
        pandas.DataFrame: The DataFrame containing the time data from the LAMMPS dump file.
        pandas.DataFrame: The DataFrame containing the trajectory data from the LAMMPS dump file.
        pandas.DataFrame: The DataFrame containing the topology data from the LAMMPS dump file.
    Raises:
        FileNotFoundError: If the specified file does not exist.
    Example:
        data = lammpsdump_parser('/path/to/dump.lammpstrj')
    """
    cols=('at_id', 'mol_id', 'type', 'x', 'y', 'z')
    n_cols = len(cols)
    timesteps = []
    confs = []

    currentsize = 0
    totalsize = os.path.getsize(file)

    # Thanks to the unclear HPC policy, I have a corrupted frame in each trajectory file
    # and have to check for it. To do so, I will check if the line number is the same as
    # the atom element of the line. If not, I need to discard the data and remove the last
    # timestep entry.
    with open(file, 'r') as f, tqdm(total=totalsize, unit='M', unit_scale=True, disable=not show_pbar) as pbar:
        while line := f.readline(): # Walrus operator (Python 3.8+)

            while(line != "ITEM: TIMESTEP\n"):
                line = f.readline()

            corrupted_frame = False
            start_at_id = -1
            
            #if 'TIMESTEP' in line: # Assume first line is always `ITEM: TIMESTEP`
            ts_line = f.readline()
            if max_frames is not None and len(timesteps) > max_frames:
                break
            timesteps.append(int(ts_line))

            f.readline() # Skip `ITEM: NUMBER OF ATOMS` line
            #if 'NUMBER' in line: # And from there on, hope for the best
            nbr_line = f.readline()
            n_atoms = int(nbr_line)

            for i in range(4): # Skip `ITEM: BOX BOUNDS` section and its values
                f.readline()

            f.readline() # Skip `ITEM: ATOMS` line
            #if 'ATOMS id' in line:
            coords = np.empty((n_atoms, n_cols))
            for i in range(n_atoms):
                if not corrupted_frame:
                    crd_line = f.readline()
                    line = crd_line.split()

                    if start_at_id == -1:
                        start_at_id = int(line[0])
                        coords[i] = np.array(line)
                    elif i+start_at_id == int(line[0]):
                        coords[i] = np.array(line)
                    else:
                        print(fr"Frame {timesteps[-1]} seems corrupted. Insted of atom {i} I found atom {line}")
                        corrupted_frame = True

            if not corrupted_frame:
                confs.append(coords)
            else:
                timesteps.pop()

            pbar.update(f.tell() - currentsize)
            currentsize = f.tell()


    # Build 'time' from the timesteps with columns 'frame' and 'timestep'
    frame = np.arange(len(timesteps), dtype=int)
    if len(timesteps) == 1:
        frame[0] = timesteps[0]//10000 if ".MR." in file else timesteps[0]//100000
    timesteps = np.array(timesteps, dtype=int)
    time = pd.DataFrame(np.array([frame, timesteps]).T, columns=['frame', 'timestep'])
    time.set_index('frame', inplace=True)

    # Build `topology` from first frame with columns 'at_id', 'mol_id', 'type'
    topology = pd.DataFrame(coords[:n_atoms,:3], columns=['at_id', 'mol_id', 'type'], dtype=int)
    topology.astype({'at_id': 'category', 'mol_id': 'category', 'type': 'category' })
    topology.set_index('at_id', inplace=True)

    # Build 'trajectory' from the coordinates with columns 'frame', 'at_id', 'x', 'y', 'z'
    # a lot of data manipulation is needed to get the right shape
    confs = np.array(confs)
    n_frames = confs.shape[0]
    trj = np.array(confs).reshape( (n_frames*n_atoms, n_cols) )
    frames_repated = np.repeat(frame, n_atoms)[: , np.newaxis]
    at_id_repeated = trj[:, 0, np.newaxis]

    data = pd.DataFrame(data=np.hstack([frames_repated, at_id_repeated, trj[:, 3:]]),
                        columns=['frame', 'at_id', 'x', 'y', 'z'])
    data = data.astype({'frame': int, 'at_id': 'int'}).astype({'at_id': 'category'})
    data.set_index(['frame', 'at_id'], inplace=True)

    return time, data, topology