In this folder, you find the Julia files required to reproduce the results of the paper “Non-reciprocal torques guide self-assembly of active particles into clusters with controllable function”. The code is written using Julia version 1.10.2

-------------

Files:

cluster_detection.jl - Numerical implementation of the algorithm described in Method section B. It is used to detect the current state in the aggregation process and the time series of stable clusters for the multistability analysis

create_video.jl - Creates video of the particle dynamics from the simulation data

params.jl - Here, the simulation mode and the parameters for the simulation are specified

particle_dynamics.jl - Contains functions to compute forces and torques, impose boundary conditions, and update particle positions

run_simulation.jl - This file contains the methods to run the simulation

write_and_read_data.jl - Contains functions to write and read simulation data

-------------

Workflow for basic simulations:

1. Set simulation mode and parameters in params.jl file
2. Execute run_simulation.jl file
The data will be stored in a folder “Data”. For visualisation
3. Execute create_video.jl file
