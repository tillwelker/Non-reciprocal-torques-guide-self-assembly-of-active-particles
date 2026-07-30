# This script defines the methods for the particle dynamics


function boundary(x,y,L) # Periodic boundary in a box of size L
    x = ifelse.(x .< 0, x .+ L, x)
    y = ifelse.(y .< 0, y .+ L, y)
    x = ifelse.(x .> L, x .- L, x)
    y = ifelse.(y .> L, y .- L, y)
    return x,y
end


function inital_condition(N,L) # Returns the initial condition of position and orientation
    x = zeros(N)
    y = zeros(N)
    theta = 2*pi .* rand(N) # The initial orientations are random

    if N == 4   # For N=4, particles are randomly placed in the quadrants (this is used for the assembly simulation) 
        x = rand(4) *(L/2-1) .+ [0,0,L/2,L/2]
        y = rand(4) *(L/2-1) .+ [0,L/2,0,L/2]
        return x,y,theta
    end

    counter = 0
    for ix in 1:ceil(Int,sqrt(N))   # For N≠4, the assembly dynamics are not studied, and particles are placed on a grid
        for iy in 1:ceil(Int,sqrt(N))
            counter += 1
            if counter > N
                continue
            end
            x[counter] = L./ceil(sqrt(N))*ix
            y[counter] = L./ceil(sqrt(N))*iy      
        end
    end

    return x,y,theta
end


function force(x,y,theta,params) # Compute forces and torques
    N,Γ0,v0,L,R,ϵ,dt = params

    fx = zeros(N)
    fy = zeros(N)
    torque = zeros(N)

    for i in 1:N # Iterate over all particles i

        
        dx = x .- x[i] # Compute distances 
        dy = y .- y[i]
        dx = ifelse.(dx .< -L/2, dx .+ L, dx) # Apply periodic boundary (this method works for short-range interactions of distance R<L/2)
        dy = ifelse.(dy .< -L/2, dy .+ L, dy)
        dx = ifelse.(dx .> L/2, dx .- L, dx)
        dy = ifelse.(dy .> L/2, dy .- L, dy)
        dr2 = dx .^2 .+ dy .^2

        for j in i:N # Iterate over all particles j>i
            if j == i
                continue
            end
            if dr2[j] < R^2 # Applies torques within range (note they are not reciprocal)
                torque[i] += Γ0*(cos.(theta[i]) * dy[j]-sin.(theta[i]) * dx[j])/sqrt(dr2[j]) 
                torque[j] += -Γ0*(cos.(theta[j]) * dy[j]-sin.(theta[j]) * dx[j])/sqrt(dr2[j]) 
            end
            if dr2[j] < 2^(1/3) # Applies reciprocal WCA potential force
                ff = 48*ϵ*(1/dr2[j]^4)*(1/dr2[j]^3-0.5)
                fx[i] -= ff *dx[j]
                fy[i] -= ff *dy[j]
                fx[j] += ff *dx[j]
                fy[j] += ff *dy[j]
            end
        end
    end
    return fx,fy,torque
end


function update(x,y,theta,params,active = true) # Update particle positions and orientations
    N,Γ0,v0,L,R,ϵ,dt = params

    fx,fy,torque = force(x,y,theta,params) # Computes force and torque

    if active # Updates positions and orientations using activity + force + torque + noise
        x .+= (fx./3.0 .+ v0 .*cos.(theta)) .* dt .+ (sqrt(2/3*dt) .*randn(N))
        y .+= (fy./3.0 .+ v0 .*sin.(theta)) .* dt .+ (sqrt(2/3*dt) .*randn(N))
        theta .+= (sqrt(2*dt) .*randn(N)) .+ torque.*dt
    else # Updates positions and orientations using force + noise
        x .+= (fx./3.0) .* dt .+ (sqrt(2/3*dt) .*randn(N))
        y .+= (fy./3.0) .* dt .+ (sqrt(2/3*dt) .*randn(N))
        theta .+= (sqrt(2*dt) .*randn(N)) 
    end
    x,y = boundary(x,y,L) # Applies periodic boundary condition
    return x,y,theta
end