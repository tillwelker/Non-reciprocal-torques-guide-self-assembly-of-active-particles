# Use this file to define the parameters of your simulation

module Params

const simulation_mode = 1   # Choose: 1...simulation with fixed duration, 2...simulation running until a predefined target-configuration is assembled, 3...assembled + stochastic resets
const N = 6                 # particle Number
const Γ0 = 100.0            # torque amplitude
const v0 = 30.0             # propulsion speed (Peclet number Pe=3*v0)
const L = 20.0              # box size
const R = 1.5               # torque interaction range
const ϵ = 100.0             # WCA potential strength
const dt = 10.0^(-5)        # timestep of the simulation

const params = (N,Γ0,v0,L,R,ϵ,dt)


# for simulation mode 1
const totaltime = 10000      # dimensionless simulation time 
# for simulation mode 1 & 3
const savetime = 0.1        # timestep in which files are saved (If this is changed adjustments at other places might be necessery to ensure the plotted times are not off by a constant factor)
# for simulation mode 2 & 3
const repeats = 5          # number of consecutive assembly simulations
# for simulation mode 3
const reset_r = 0.1         # reset rate
const reset_tau = 5.0       # reset duration
const savetrajectory = true # determines if particle trajectories are saved
end