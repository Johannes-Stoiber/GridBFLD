# Gridding BFLD of Cosmologcial SPH Simulations
# FILE: 	GridBFLD_serial.jl

using GadgetIO
using HDF5
using GridBFLD

function main()
	#Input Parameters
	#snapbase = "/project/ocean2/users/jstoiber/sims/Box4/hr_mhd_bturb/snapdir_009/snap_009"
	#outname = "/project/ocean2/users/jstoiber/gridded/Box4_hr_mhd_bturb_009"
	snapbase = "/project/ocean3/Local/3072/nonrad_mhd_crs_new/snapdir_000/snap_000"
	outname = "/project/ocean2/users/jstoiber/gridded/SLOW-3072-mhd-1024-0-2048"

	# Cut out center 250 Mpc/h of Box
	center = [500,500,500].*1e3/2
	WorkingBoxSize = 250 * 1e3
	###################################################
	#### for Zoom In Simulation of other cut outs #####
	#center = vec(read_subfind(subbase, "GPOS", [0])) #kpc/h 
	#rvir = read_subfind(subbase, "RCRI", [0])[1] #kpc/h 
	#WorkingBoxSize = 6rvir
	###################################################

	Ngrid = 1024
	snmin = 0
	snmax = 2047
	#k = GridBFLD.WendlandC4(3) # SLOW_Bturb
	k = GridBFLD.WendlandC4(3) # SLOW_CRs
	#k = GridBFLD.WendlandC6(3) # What Box4_test was run with, = 295 DesNumNgb
	#k = GridBFLD.Cubic(3)	    # What P-Extract uses, also uses 295 DesNumNgb
	use_keys = true
	slab_thickness_boost = 1.

	#Calculated Parameters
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
