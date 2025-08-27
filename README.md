# README.md
This folder contains the code related to the numerical simulations and analysis of the paper `Organisation and dynamics of individual DNA segments in topologically complex genomes` by Saminathan Ramakrishnan, Auro Varat Patnaik, Guglielmo Grillo, Luca Tubiana, and Davide Michieletto.  A [preprint can be found on ArXiv](https://arxiv.org/abs/2504.11340).


In the following, the numerical prefix indicates the step order in the pipeline.  
Although a bit improper, the terms `circle` and `ring` are used interchangeably in the code; for example the term "maxiring" refers to "maxicircle".


## 1_Topology_Generation
This folder contains the code used to generate the initial topologies starting from the minicircle disk and the three linked maxicircles. The corresponding section is _SI XXX_.  

The five folders are independent and contain:
1. `[folder_name]` the starting file
2. `collapse.job.pbs` the file used to run the preliminary simulation
3. `input.lmp` the lammps file used
4. `latest.restart.dat` the generated topology that serves as input file in the next step


## 2_Production_Runs
This folder contains the code used to perform the production runs, including the equilibration steps.  

The five folders are independent and contain:
1. `[folder_name]` the starting file
2. `production.chain.job.sh` the script used to set up the chain jobs
2. `production.job.pbs` the file used to run the simulation
3. `production.lmp` the lammps file used
4. `latest.restart.dat` the final configuration obtained at the end of the run

**Due to their size, the output `lammpstrj` files are not provided. They can be obtained by running the scripts.

## 3_Analysis
Notebooks and results used for the analysis. The analysis and its steps are performed mainly via three tools:
- Python notebooks (contained in the folder `0_notebooks`): these are executed one after the other to obtain the various quantities;
- C code `4_libs/diffuse-like-an-egyptian` which performs the analysis of the MSD and dMSD on the trajectories;
- C code Kymoknot (not provided, see Tubiana, L., Polles, G., Orlandini, E. et al. KymoKnot: A web server and software package to identify and locate knots in trajectories of linear or circular polymers. [Eur. Phys. J. E 41, 72 (2018)](https://doi.org/10.1140/epje/i2018-11681-0), [code available on github](https://github.com/luca-tubiana/KymoKnot).) which is used to simplify the configurations without modifying the topologies.

Moreover, VMD is required to align the simulation to the last frame.

### 0_notebooks
#### 01_01 Raw Trajectory Converter.ipynb
Takes the `lammpstr` file specified in the `WD` folder and converts it into three dataframes:
- `time`: Timesteps available in the lammpstrj file
- `data`: position of the particles at each timestep
- `topology`: relation between particles, type of the particles and molecules

The files `latest.restart.dat` is then used to compute the linking between each circle (both minicircles and maxicirlces).  
Finally, the script `VMDAlign.sh` is used to align the trajectory to the last frame. The aligned trjectory is saved to disk and also converted to `pkl` format.

#### 01_01 TopoMap_with_Simplification.ipynb
Takes the `latest.restart.dat` file specified in the `WD` folder and computes the statistic of the linking between minicircles and maxicircles as explained in section _SI XXX_.  
This notebook requires a working installation of Kymoknot. See Tubiana, L., Polles, G., Orlandini, E. et al. KymoKnot: A web server and software package to identify and locate knots in trajectories of linear or circular polymers. [Eur. Phys. J. E 41, 72 (2018)](https://doi.org/10.1140/epje/i2018-11681-0`).  
The simplification output is provied in the `TopologySimplification` folder.

#### 01_02 Trajectory Properties.ipynb
Reads a trajectory converted using `01_01 Raw Trajectory Converter.ipynb` by specifying the same `WD` directory and computes:
- The motion of the centre of mass
- The radius of gyration
- Asphericity, acylyndricity, and anisotropy
- The three eigenvalues (squared) of the gyration tensor
both for the raw trajectory and the aligned one. Preliminary plots related to these quantities are generated and the data is saved to file.

#### 02_01 Equilibration.ipynb
Reads the output generate using `01_02 Trajectory Properties.ipynb` by specifying the same `WD` directory.
The equilibration time is then computed as the time where 5% of the data related to the radius of gyration is out of the 2 standard deviations from the mean.  
The plots are repeated but considering only the equilibrated trajectory.


#### 02_02 Tensor of Gyration.ipynb
Reads the output generate using `02_01 Equilibration.ipynb` by specifying the same `WD` directory and computes the histogram of the eigenvalues on the whole equilibrated trajectory.


#### 02_03 Mesh Analysis.ipynb
Reads a trajectory converted using `01_01 Raw Trajectory Converter.ipynb` and computes the both the mean curvature and the gaussian curvature over the whole trajectory using python's binding for libgl. The data is then saved to disk.

#### `AD_01_01 TopoMap_with_Simplification.ipynb`, `AD_02_02 Tensor of Gyration.ipynb`, `AD_02_03_Curvature.ipynb`
`AD` stands for `Aggregated Data`. These notebooks take the data from the respective notebook withouth the prefix `AD` and plot all of them into a single plot.

### `MSD` and `dMSD`
Contain the corresponding analysis performed using the C code available in the `diffuse-like-an-egyptian` folder.  
The code can be compiled using cmake and the provided `CMakeLists.txt` file. Inside each folder there is a `analyze.sh` script which runs the analysis automatically.  
The notebooks inside the folder generate the corresponding plots.

### `Gaussian_Curvature`
Contains the gaussian curvature for each frame for each trajectory.

## 4_libs
Python and C libraries and tools used to perform the analysis.

### diffuse-like-an-egyptian
Three tools are available:
- compute_dMSD_mini.c
- compute_dMSD.c
- computeMSD.c
each can be compiled using cmake and the `CMakeLists.txt` provided. For their execution, refeer back to the section _`MSD` and `dMSD`_. 

### `kNetwork`, `lib`, `topolegacy`, and `tools`
Python libraries imported in the notebooks. Refeer to the corresponding notebook for their usage.


## External libraries and software version
- gcc (Ubuntu 11.4.0-1ubuntu1~22.04.2) 11.4.0
- VMD for MACOSXX86_64, version 1.9.4a57 (April 27, 2022)
- The python libraries included in the `4_libs/environment.yml` file

## Authors
- Main author: Guglielmo Grillo, guglielmo _dot_ grillo _at_ unitn.it
- second author: Luca Tubiana, luca _dot_ tubiana _at_ unitn.it
