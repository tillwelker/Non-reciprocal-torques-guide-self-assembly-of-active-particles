include("params.jl") # Imports the set parameters
using .Params

include("write_and_read_data.jl") # Defines functions to read and write data


function get_adjacency_list(x,y,params) # This returns a list of lists [[neighbours of particle 1],[neighbours of particle 2],...] (This contains the same information as the adjacency matrix A)
    N,Γ0,v0,L,R,ϵ,dt = params

    adjacency_list = [] # This is the list of neighbour lists
    for i in 1:N # Iteration over all particles
        iList = [] # This is the list of neighbours of particle i

        dx = x[i] .- x # Compute distances 
        dy = y[i] .- y 
        dx = ifelse.(dx .< -L/2, dx .+ L, dx) # Apply periodic boundary (this method works for short-range interactions of distance R<L/2)
        dy = ifelse.(dy .< -L/2, dy .+ L, dy)
        dx = ifelse.(dx .> L/2, dx .- L, dx)
        dy = ifelse.(dy .> L/2, dy .- L, dy)

        dr2 = dx.^2 .+ dy.^2 # Get squared distance

        for j in setdiff(1:N, [i])  # Iteration over all particles which are not i
            if dr2[j] < R^2 # If particles are in the torque interaction range they are considered neighbours
                push!(iList,j) # Attach neighbours to neighbour list of particle i
            end
        end
        push!(adjacency_list,iList) # Attach neighbourlist of particle i to the list of neighbour lists
    end
    return adjacency_list
end

function get_neighbour_number(adjacency_list) # This returns the ordered list of neighbour numbers (in the paper the output of this is called b) E.g. if particles 1,2,3,4 have 2,3,2,3 neighbours the returns [2,2,3,3]
    neighbour_number = []
    for elem in adjacency_list
        push!(neighbour_number,size(elem)[1])
    end
    return sort(neighbour_number)
end

function checkmerger(x,y) # This method checks for the four particle cluster if the final structure is reached
    if get_neighbour_number(get_adjacency_list(x,y)) == [2,2,3,3]
        return true
    end
    return false
end


function clusterlist(N) # get_neighbour_number of the empirically observed stable clusters (In the paper this is {c_i})
    if N == 2
        return [[1,1]]
    elseif N == 3
        return [[2,2,2]]
    elseif N == 4 
        return [[2,2,3,3]]
    elseif N == 5
        return [[2,2,3,3,4]]
    elseif N == 6
        return [[2,2,2,4,4,4],[2,2,3,3,3,5],[2,2,3,3,4,4]]
    elseif N == 7
        return [[3,3,3,3,3,3,6],[2,2,2,3,4,4,5]]
    end
    return []
end


function get_cluster_intervals(x,y,params,resolve_microstates = false) # This function return a list of intervals in which the cluster is in a certain state. E.g. for N=6 the list [[1,1,16],[2,17,41],[3,42,66],[2,67,99]] would tell that the cluster is in state 1 (Triangle) from savestep 1-16, in state 2 (Chevron) from savestep 17-41 etc. The optional argument resolve_microstates controlles if transitions between different configurations of the same macrostate (e.g. tumbling) are recorded
    N,Γ0,v0,L,R,ϵ,dt = params

    totalit=size(x)[1] # All stored steps to iterate over
    stable_clusters = clusterlist(N) # This gives a list of all stable clusters with particle number N (in the paper this is {c_i}). The cluster index i refers to the index of the observed stable cluster in the list of stable_clusters

    cluster_intervals = [] # The cluster index and the start and end of the interval will be stored here 

    #lsc stands for last stable cluster

    cluster_idx_lsc = nothing  # Cluster index of the last stable cluster (set to nothing because there has not been a stable cluster yet)
    adjacency_list_lsc = nothing  # adjacency_list of the last stable cluster (set to nothing because there has not been a stable cluster yet)

    cluster_idx = -1 # Cluster index of the current cluster (because at the start no cluster has formed yet it is set to -1)  
    adjacency_list = [[] for i in 1:N] # Current adjacency_list

    it_enter = nothing # This stores the time the current stable cluster was formed
    it_leave = nothing # This stores the time the last stable cluster was dissolved


    for it in 1:Int(totalit) #Adjust time depending if we only sample after aggregation or not
        xi = get_time(x,it) # x positions of the particles in the current time step
        yi = get_time(y,it)
        adjacency_list_new = get_adjacency_list(xi,yi,params) # adjacency_list in the current time step
        neighbour_number_new = get_neighbour_number(adjacency_list_new) # sorted neighbour number list in the current time step

        cluster_idx_new = findfirst(==(neighbour_number_new), stable_clusters) # gives the cluster index corresponding to the current configuration
        if isnothing(cluster_idx_new)
            cluster_idx_new = -1  # -1 corresponds to none the the clusters above
        end

        if adjacency_list != adjacency_list_new # True if the adjacency_list is different from the last step (Most of the complexity of the following if statements comes from the challenge of detecting tumbling events)
            if cluster_idx != -1 # If the cluster in the last step was stable it_leave is set to the current step
                it_leave = it
            end

            if cluster_idx_new != -1 && adjacency_list_new != adjacency_list_lsc # If the new cluster is stable and has a different adjacency matrix than the last stable one the state has changed

                if cluster_idx_new != cluster_idx_lsc || resolve_microstates # We record the change if either (1) the last cluster and the current one have different cluster indexes (e.g. Chevron -> Triangle) or (2) we are resolving transitions between microstates (e.g. tumbling Chevron -> Chevron with different neighbours)
                    if !isnothing(cluster_idx_lsc) # We add the last stable cluster to the list of cluster intervals
                        push!(cluster_intervals,[cluster_idx_lsc,it_enter,it_leave-1])
                    end
                    it_enter = it # The new cluster was entered at the current step
                    cluster_idx_lsc = cluster_idx_new # The current cluster is now the last stable one
                    adjacency_list_lsc = adjacency_list_new 
                end
            end
        end

        cluster_idx = cluster_idx_new # The current cluster index is updated
    end

    if cluster_idx != -1 # This adds the final state to the list
        push!(cluster_intervals,[cluster_idx,it_enter,Int(totalit)])
    end

    return cluster_intervals
end