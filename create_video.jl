# This script allows you to create a video of the simulation data

using PyPlot
using Statistics
include("write_and_read_data.jl") 
include("params.jl")
using .Params



function setvis_snap(size = 2) # Visual setup for the snapshot
    plt.clf()
    fig, ax = plt.subplots(figsize = (size,size))
    fig = plt.gcf()
    fig.patch.set_alpha(0)
    plt.xlim(0,L)
    plt.ylim(0,L)
    plt.xticks([])
    plt.yticks([])
    return fig,ax
end



function create_video(path,output_file,params,savesteptot = nothing) #  Create the video with the name "output_file" for simulation with parameters params, for which data is saved in the document at "path". The argument "savesteptot" sets the number of plotted steps. If savesteptot is not specified, all the saved steps are plotted

    x,y,theta = get_data(path)

    if isnothing(savesteptot)   # If no savesteptot is specified, all the steps are plotted
        savesteptot = size(x)[1]    
    end

    for it in 1:1:savesteptot # Iteration over saved timesteps
        if 100*it/savesteptot%1 == 0
            println("$(it/savesteptot*100)% ") # Print progress
        end

        fig,ax = setvis_snap()  

        for i in 1:N
            circle = PyPlot.matplotlib.patches.Circle((x[it,i], y[it,i]), R/2, fc="C$(i-1)",ec = "none",alpha = 0.5,zorder = 0)  # Semitransparent circles represent the torque interaction range
            ax.add_patch(circle)

            circle = PyPlot.matplotlib.patches.Circle((x[it,i], y[it,i]), 1/2, fc="C$(i-1)",ec = "none") # Solid circles represent the particle radius
            ax.add_patch(circle)
        end

        plt.text(1,1,"t=$(round(it*0.1,digits = 1))") # Plot time
        plt.savefig(string("Create_Video/temp_frame_",Int(it),".png"),  bbox_inches = "tight",pad_inches=0.01,dpi = 600) # Save snapshot
        plt.close()
    end

    run(`ffmpeg -r $(30) -i Create_Video/temp_frame_%d.png -c:v libx264 -pix_fmt yuv420p $output_file`) # Create Video


    rm("Create_Video"; recursive=true, force=true) # Delete old files
end

mkpath("Create_Video") # Creates folder Create_Video if it does not exist


# By default, the video is plotted for the parameters given in params.jl. If needed, they can be adjusted manually here
params,reset_r,reset_tau =  Params.params,Params.reset_r,Params.reset_tau
N,Γ0,v0,L,R,ϵ,dt = params

# Depending on the file management, the paths might need to be adjusted

if Params.simulation_mode == 1 # Adjusts input path to simulation mode
    path = string("./Data/N",N,"R",R,"Gam",Γ0,"v",v0,"L",L)
    output_file = string("./video_N",N,"R",R,"Gam",Γ0,"v",v0,"L",L,".mp4")
    create_video(path,output_file,params) # This creeates the video
end

if Params.simulation_mode == 3 # Adjusts input path to simulation mode
    i = 2 # Choose the run plotted
    path = "./Data/assemblytrajectory_N$(N)R$(R)Gam$(Γ0)v$(v0)L$(L)run$(i).txt"
    output_file = string("./video_N$(N)R$(R)Gam$(Γ0)v$(v0)L$(L)run$(i).mp4")
    create_video(path,output_file,params) # This creeates the video
end