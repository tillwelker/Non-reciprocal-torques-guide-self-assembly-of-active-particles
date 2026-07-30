# This files provies the methods needed to write and read in simulation data.

using FileIO
using CSV
using DataFrames


function save(filename, array) # Save an array to a file with name filename
    file = open(filename, "a")
    for (i,entry) in enumerate(array)
        print(file, string(entry))
        if i<size(array)[1] 
            print(file,", ")
        end
    end
    print(file,"\n")
    flush(file)
end


function get_data(filepath,activityregulation=false) # Read in saved data. One array, e.g. x, contrains the positions of all particles at all saved times. For simulations where activity is not regulated/there are no resets (activityregulation=false), this returns positions and orientations. If activity is regulated (activityregulation=true), active is 0 if activity is off and 1 if it is on
    datax = CSV.File(filepath*"/x.txt"; header=false) |> DataFrame
    x = Matrix(datax)
    datay = CSV.File(filepath*"/y.txt"; header=false) |> DataFrame
    y = Matrix(datay)
    datatheta = CSV.File(filepath*"/theta.txt"; header=false) |> DataFrame
    theta = Matrix(datatheta)

     if activityregulation
        dataactive = CSV.File(filepath*"/active.txt"; header=false) |> DataFrame
        active = Matrix(dataactive)
        return x,y,theta,active
    end

    return x,y,theta
end


function get_time(array,it) # Returns the values of an array at a given time-index it
    return array[it,:]
end


function get_trajectory(array,iparticle) # Returns the timeevolution of the quantity saved in array, for the particle with index iparticle
    return array[:,iparticle]
end