# Gridding BFLD of Cosmologcial SPH Simulations
# FILE: 	GridBFLD_serial.jl

using GadgetIO
using HDF5
using GridBFLD

function read_params(filename::String; verbose::Bool=true, divider::String="=", skipcomments::Bool = true, comments::String = "#")
    params = Dict{String, String}()
    println("Reading parameters from file...")
    open(filename, "r") do file
        for line in eachline(file)
            line = strip(line)
            #if verbose; println(line); end
            #Skip empty lines and comments
            if isempty(line) || ( startswith(line ,comments) && skipcomments ) 
                #if verbose; println("skipped"); end
                continue
            end 
            key, value = split(line, divider, limit=2)
            params[strip(key)] = strip(value)
            result = strip(key)*"="*strip(value)
            if verbose; println(result); end 
        end 
    end
    return params
end 

function main()
	params = read_params(ARGS[1])
	#Input Parameters
	snapbase = params["snapbase"]
	outname = params["outname"]
	snmin = parse(Int64, params["snmin"])
	snmax = parse(Int64, params["snmax"])
	Ngrid = parse(Int64, params["Ngrid"])
	use_keys = parse(Bool, params["use_keys"])
	slab_thickness_boost = parse(Float64, params["slab_thickness_boost"])
	xcenter = parse(Float64, params["xcenter"])
	ycenter = parse(Float64, params["ycenter"])
	zcenter = parse(Float64, params["zcenter"])
	WorkingBoxSize = parse(Float64, params["WorkingBoxSize"])
	zoomin = parse(Bool, params["zoomin"])
	k = params["k"]
	
	#Calculated Parameters
	center = [xcenter,ycenter,zcenter]
	if any(center .< 0)
		center = nothing
	end 
	
	if WorkingBoxSize < 0
		WorkingBoxSize = nothing
	end
	#### for Zoom In Simulation of other cut outs #####
	if zoomin
		subbase = params["subbase"]
		center = vec(read_subfind(subbase, "GPOS", [0])) #kpc/h 
		rvir = read_subfind(subbase, "RCRI", [0])[1] #kpc/h 
		rvir_factor = parse(Float64, params["rvir_factor"])
		WorkingBoxSize = rvir_fator*rvir
	end
	
	if k == "WendlandC2"
		k = GridBFLD.WendlandC2(3)
	elseif k == "WendlandC4"
		k = GridBFLD.WendlandC4(3)
	elseif k == "WendlandC6"
		k = GridBFLD.WendlandC6(3)
	elseif k == "WendlandC8"
		k = GridBFLD.WendlandC8(3)
	elseif k == "Cubic"
		k = GridBFLD.Cubic(3)
	elseif k == "Quintic"
		k = GridBFLD.Quintic(3)
	else
		error("Requested Kernel not available!")
	end 

	outname = outname*"-$(Ngrid)-$(snmin)-$(snmax)-$(WorkingBoxSize)"
	numfiles = snmax - snmin + 1
	slab_thickness = Int(ceil(max(1, slab_thickness_boost*cld(Ngrid, 8 * Threads.nthreads()))))
	h = read_header(snapbase*".0")
	boxsize = !isnothing(WorkingBoxSize) ? WorkingBoxSize : h.boxsize
	snmax = min(snmax,numfiles-1)
	periodic = (boxsize == h.boxsize)

	println(">> Running GridBFLD_serial.jl on $(Threads.nthreads()) Threads<<")
	grid = zeros(Float32,3, Ngrid,Ngrid,Ngrid)
	mem = sizeof(grid)/1024^2
	println("Needed memory for grid: $(mem*1024) KB, $(mem) MB, $(mem/1024) GB")
	@time GridBFLD.loop_through_files(snapbase,grid,snmin,snmax,boxsize,k,center=center,slab_thickness=slab_thickness, use_keys = use_keys, periodic = periodic)

	println("Saving as $(outname).h5")
	h5open(outname*".h5", "w") do f 
		write(f, "Bx", grid[1,:,:,:])
		write(f, "By", grid[2,:,:,:])
		write(f, "Bz", grid[3,:,:,:])
		write(f, "z", h.z )
	end
end

main()
