# Gridding BFLD of Cosmologcial SPH Simulations
# FILE: 	GridBFLD_serial.jl

using GadgetIO
using HDF5
using GridBFLD

function main(snapbase, outname, center, WorkingBoxSize, Ngrid, snmin, snmax, k, use_keys, slab_thickness_boost)
	#Input Parameters
	#snapbase = "/hppfs/scratch/09/di93buc2/sims/Local/3072/SLOW_bturb/snapdir_000/snap_000"
	#outname = "/dss/dssfs02/pr62go/pr62go-dss-0001/Local/3072/nonrad_mhd_bturb/SLOW-3072-bturb-000"

	#center = nothing
	#WorkingBoxSize = nothing
	#### for Zoom In Simulation or other cut outs #####
	#center = vec(read_subfind(subbase, "GPOS", [0])) #kpc/h 
	#rvir = read_subfind(subbase, "RCRI", [0])[1] #kpc/h 
	#WorkingBoxSize = 6rvir
	###################################################

	#Ngrid = 1024
	#snmin = 0
	#snmax = 1023
	#k = GridBFLD.WendlandC4(3)
	#use_keys = false
	#slab_thickness_boost = 1.

	#Calculated Parameters
	outname = outname*"-$(Ngrid)-$(snmin)-$(snmax)"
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
	end
end

function run()
    Ngrid = 2014
    snmin = 0
    snmax = 1023 
    k = GridBFLD.WendlandC4(3)
    use_keys = false
    slab_thickness_boost = 1.
    center = nothing
    WorkingBoxSize = nothing
	
    snapbase = "/hppfs/scratch/09/di93buc2/sims/Local/3072/SLOW_bturb/snapdir_000/snap_000"
    outname = "/dss/dssfs02/pr62go/pr62go-dss-0001/Local/3072/nonrad_mhd_bturb/SLOW-3072-bturb-000"
    main(snapbase, outname, center, WorkingBoxSize, Ngrid, snmin, snmax, k, use_keys, slab_thickness_boost)
   
    snapbase = "/hppfs/scratch/09/di93buc2/sims/Local/3072/SLOW_bturb/snapdir_000/snap_001"
    outname = "/dss/dssfs02/pr62go/pr62go-dss-0001/Local/3072/nonrad_mhd_bturb/SLOW-3072-bturb-001"
    main(snapbase, outname, center, WorkingBoxSize, Ngrid, snmin, snmax, k, use_keys, slab_thickness_boost)
    
    snapbase = "/hppfs/scratch/09/di93buc2/sims/Local/3072/SLOW_bturb/snapdir_000/snap_002"
    outname = "/dss/dssfs02/pr62go/pr62go-dss-0001/Local/3072/nonrad_mhd_bturb/SLOW-3072-bturb-002"
    main(snapbase, outname, center, WorkingBoxSize, Ngrid, snmin, snmax, k, use_keys, slab_thickness_boost)
    
    snapbase = "/hppfs/scratch/09/di93buc2/sims/Local/3072/SLOW_bturb/snapdir_000/snap_003"
    outname = "/dss/dssfs02/pr62go/pr62go-dss-0001/Local/3072/nonrad_mhd_bturb/SLOW-3072-bturb-003"
    main(snapbase, outname, center, WorkingBoxSize, Ngrid, snmin, snmax, k, use_keys, slab_thickness_boost)
    
    snapbase = "/hppfs/scratch/09/di93buc2/sims/Local/3072/SLOW_bturb/snapdir_000/snap_004"
    outname = "/dss/dssfs02/pr62go/pr62go-dss-0001/Local/3072/nonrad_mhd_bturb/SLOW-3072-bturb-004"
    main(snapbase, outname, center, WorkingBoxSize, Ngrid, snmin, snmax, k, use_keys, slab_thickness_boost)
    
    snapbase = "/hppfs/scratch/09/di93buc2/sims/Local/3072/SLOW_bturb/snapdir_000/snap_005"
    outname = "/dss/dssfs02/pr62go/pr62go-dss-0001/Local/3072/nonrad_mhd_bturb/SLOW-3072-bturb-005"
    main(snapbase, outname, center, WorkingBoxSize, Ngrid, snmin, snmax, k, use_keys, slab_thickness_boost)
    
    snapbase = "/hppfs/scratch/09/di93buc2/sims/Local/3072/SLOW_bturb/snapdir_000/snap_006"
    outname = "/dss/dssfs02/pr62go/pr62go-dss-0001/Local/3072/nonrad_mhd_bturb/SLOW-3072-bturb-006"
    main(snapbase, outname, center, WorkingBoxSize, Ngrid, snmin, snmax, k, use_keys, slab_thickness_boost)
end 

#main()
run()
