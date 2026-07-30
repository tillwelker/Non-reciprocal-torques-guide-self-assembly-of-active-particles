# In this file the functions running the simulations are defined and executed

include("particle_dynamics.jl") # Defines the function for the particle dynamics
include("write_and_read_data.jl") # Defines functions to read and write data
include("params.jl") # Imports the set parameters
include("cluster_detection.jl") # Methods for cluster detection for assembly simulations
using .Params


function run_simulation_with_fixed_duration(params,totaltime,savetime) # Run simulation with parameters params for duration totaltime which are saved every savetime
    N,Γ0,v0,L,R,ϵ,dt = params

    path = string("./Data/N",N,"R",R,"Gam",Γ0,"v",v0,"L",L) # Creates output folder 
    mkdir(path)
    
    x,y,theta = inital_condition(N,L) # Sets initial position
    totalsteps = round(Int,totaltime/dt) # Converts time in characteristic unit to time in simulation steps 
    savesteps = round(Int,savetime/dt)

    for it in 1:totalsteps # Iteration over all time steps 
        x,y,theta = update(x,y,theta,params) # Updates positions and angles
        if (it-1)%savesteps == 0 
            if ((it-1)/totalsteps*1000)%1.0 == 0.0 
                println("t: ", it/totalsteps, " x: ",x[1]," y: ", y[1], " theta: ", theta[1]) # Prints progress
            end
            save(path*"/x.txt",x) # Saves x positions 
            save(path*"/y.txt",y) # Saves y positions 
            save(path*"/theta.txt",theta) # Saves orientations
        end
    end
end


function run_assembly_simulation(params,repeats) # Runs assembly simulations with parameters params for multiple repeats. The assembly pathways and times are saved. NOTE: works only for N=4 particles for other particle numbers the function needs to be adjusted. 
    N,Γ0,v0,L,R,ϵ,dt = params

    for i in 1:repeats # Iteration over the repeats
        println("----------- RUN $i -----------") # Prints progress

        it = 0 # time step
        stop = false # When the cluster is assembled this is set to true such that the simulation stops

        assembly_step = 0 # stores the current step of the assembly
        itstep = 0 # stores the time of the current step started

        path_chosen = nothing # stores which path was taken during the assembly
        t1,t2,t3 = nothing,nothing,nothing # stores the duration of the assembly steps

        x,y,theta = inital_condition(N,L) # Set initial positions and orientations

        while !stop # Loops until the cluster is assembled
            it = it+1 # Update time step
            x,y,theta = update(x,y,theta,params) # Update positions and orientations

            if it%10 == 0 # Checks cluster configuration every 10th time step (to reduce numerical cost)
                adjacency_list = get_adjacency_list(x,y,params) # Compute adjacency list 
                neighbour_number = get_neighbour_number(adjacency_list) # Compute neighbour number list 
                if neighbour_number == [0,0,1,1] && assembly_step == 0 # Detects when two particles meet for the first time
                    print("0 -> 1 ") 
                    t1 = it*dt # Save time of the assembly step
                    assembly_step = 1  
                    itstep = it # Save time step of the assembly step
                elseif neighbour_number == [1,1,1,1] && assembly_step <= 1 # Detects the first time the second assembly step occurs (if the system follows pathway 1)
                    print("1 -> 2.1 ")
                    t2 = dt*(it-itstep)
                    path_chosen = 1 # Stores that the cluster followed pathway 1
                    itstep = it
                    assembly_step = 2.1
                elseif neighbour_number == [0,2,2,2] && assembly_step <= 1 # Detects the first time the second assembly step occurs (if the system follows pathway 2)
                    print("1 -> 2.2 ")
                    t2 = dt*(it-itstep)
                    path_chosen = 2 # Stores that the cluster followed pathway 2
                    itstep = it
                    assembly_step = 2.2
                elseif neighbour_number == [2,2,3,3] # Detects when the cluster is fully assembled
                    if assembly_step == 2.1 
                        println("2.1 -> 3 ")
                        t3 = dt*(it-itstep)
                    elseif assembly_step == 2.2
                        println("2.2 -> 3 ")
                        t3 = dt*(it-itstep)
                    end
                    stop = true # Stops the loop
                end
        
            end
        end

        shared_log = string("./Data/assembly_N$(N)R$(R)Gam$(Γ0)v$(v0)L$(L).txt") # Location for the stored data
        open(shared_log, "a") do f
            lock(f)
            try
                println(f, "$path_chosen, $t1, $t2, $t3") # Saves chosen pathway and the duration of the assembly steps
            finally
                unlock(f)
            end
        end
    end
end



function run_assebly_with_reset_simulation(params,reset_r,reset_tau,repeats,savetime,savetrajectory=false) # Runs assembly simulations with resets for parameters params and multiple repeats. The final chosen assembly pathways, the overall time, and the number of resets are saved. If savetrajectory=true, the trajectory is also saved. NOTE: works only for N=4 particles for other particle numbers the function needs to be adjusted. 
    N,Γ0,v0,L,R,ϵ,dt = params

    for i in 1:repeats
    
        println("----------- RUN $i -----------")

        x,y,theta = inital_condition(N,L) # Set initial conditions
    
        it = 1
        stop = false

        assemblytime = nothing # Stores assembly time
        resetnumber = 0 # Stores number of resets
        active = true # If =true particles propel and have non-reciprocal torques if =false they dont
        passivefor  = nothing # remaining duration the particles are passive
        path_chosen = nothing # chosen assembly path

        filepath_trajectory = "./Data/assemblytrajectory_N$(N)R$(R)Gam$(Γ0)v$(v0)L$(L)run$(i).txt" # Path where assembly trajectory is saved (provided savetrajectory=true)
        if savetrajectory
            mkdir(filepath_trajectory)
        end
        while !stop # Loops until the cluster is assembled

            if active # If particles are active
                rand_var = rand()
                if rand_var < reset_r*dt # Make particle passive with rate reset_r
                    println("passive t=$(it*dt)")
                    active = false # Turn off activity
                    passivefor = reset_tau*Int(round(1/dt)) # Set the remaining passive duration to reset_tau
                    resetnumber = resetnumber+1 # Count the resets
                end
            else # If particles are passive
                passivefor = passivefor - 1 # The remaining passive duration is reduced by one step
                if passivefor <= 0 # If the remaining passive duration reaches zero the particles are made active again
                    println("active t=$(it*dt)") 
                    active = true
                    passivefor = nothing
                end
            end
            
            it = it+1 # Update time step
            x,y,theta = update(x,y,theta,params,active) # Update positions and orientations (with active determining whether the particles are active)
            

            if (it-1)%round(Int,savetime/dt) == 0 && savetrajectory # Saves trajectory every savetime/dt'th step provided savetrajectory==true
                save(filepath_trajectory*"/x.txt",x)
                save(filepath_trajectory*"/y.txt",y)
                save(filepath_trajectory*"/theta.txt",theta)

                if active # If the system is active we save 1 in active 
                    save(filepath_trajectory*"/active.txt",[1])
                else # If the system is active we save 0 in active 
                    save(filepath_trajectory*"/active.txt",[0])
                end
            end

            if it%10 == 0 # Checks cluster configuration every 10th time step (to reduce numerical cost) 
                adjacency_list = get_adjacency_list(x,y,params) # Compute adjacency list 
                neighbour_number = get_neighbour_number(adjacency_list) # Compute neighbour number list 
                if neighbour_number == [1,1,1,1] # If the system is in the 2C_2 state it is set to follow path 1. Note that if the system is reset and follows another path after the reset this is overwritten
                    path_chosen = 1
                elseif neighbour_number == [0,2,2,2] # If the system is in the C_3+C_1 state it is set to follow path 2
                    path_chosen = 2 
                elseif neighbour_number == [2,2,3,3] && isnothing(assemblytime) # Checks if cluster is fully assembled for the first time
                    assemblytime = it*dt # Store assembly time
                    stop = true # Interrupt simulation
                end
            end
        end

        println("$path_chosen $assemblytime, $resetnumber") # Print result
        shared_log = string("./Data/assembly_N$(N)R$(R)Gam$(Γ0)v$(v0)L$(L)r$(reset_r)tau$(reset_tau).txt") # Filepath for saving
        open(shared_log, "a") do f
            lock(f)
            try
                println(f, "$path_chosen, $assemblytime, $resetnumber") # Save the path choose, the assembly time, and the number of resets 
            finally
                unlock(f)
            end
        end
    end
end


mkpath("Data") # Creates folder Data if it does not exist

# Depending on the mode set in Params the different types of simulation are run

if Params.simulation_mode == 1
    run_simulation_with_fixed_duration(Params.params,Params.totaltime,Params.savetime)
end

if Params.simulation_mode == 2
    run_assembly_simulation(Params.params,Params.repeats)
end

if Params.simulation_mode == 3
    run_assebly_with_reset_simulation(Params.params,Params.reset_r,Params.reset_tau,Params.repeats,Params.savetime,Params.savetrajectory)
end