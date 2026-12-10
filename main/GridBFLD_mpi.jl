# Gridding BFLD of Cosmologcial SPH Simulations
# FILE: 	GridBFLD_mpi.jl
#
# Required in SLURM Script:
# module load julia 
# module load spack (on LMU Physics)
# module load openmpi/5.0.0-gcc-13.2.0
# export UCX_ERROR_SIGNALS="SIGILL,SIGBUS,SIGFPE"
#
# Reason for the export:
# UCX (the communication layer under Open MPI) installs a handler for SIGSEGV, and Julia deliberately triggers SIGSEGV internally for GC safepoints. UCX catches those and reports them as crashes. That's why the backtrace goes through ucs_handle_error and ijl_process_events. Fix: tell UCX not to handle SIGSEGV:
#
# before submitting this script with SLURM, load the modules once and run
# julia --project -e 'using MPIPreferences; MPIPreferences.use_system_binary()'
#
# check that it worked with
# julia --project -e 'using MPI; MPI.Init(); println(MPI.Get_library_version())'
#
# Run as: mpiexec -n ${SLURM_NTASKS} julia --threads=${SLURM_CPUS_PER_TASK} --project=/path/to/project/ /path/to/script/GridBFLD_mpi.jl 

using MPI

# Initialise MPI, get communicator for all ranks, rank index, number of ranks
#MPI.Init()
MPI.Init_thread(MPI.THREAD_FUNNELED) # MPI.THREAD_FUNNELED: The process may be multi-threaded, but the application must ensure that only the main thread makes MPI calls

comm = MPI.COMM_WORLD
rank = MPI.Comm_rank(comm)
nranks = MPI.Comm_size(comm)

if rank == 0 
    using Pkg
    Pkg.activate(".")
    Pkg.instantiate()
    #load main module once ... may take some time, writing...
    using GridBFLD
    using GadgetIO
    using HDF5
    using Base.Threads
end

# all ranks wait until rank 0 is ready 
MPI.Barrier(comm)

if rank != 0 
    # now all .pid locks are removed and cache is ready 
    # all other ranks can load the module purely reading 
    using Pkg
    Pkg.activate(".")
    using GridBFLD
    using GadgetIO
    using HDF5
    using Base.Threads
end 

#Input Parameters
global const snapbase = "/project/ocean2/users/jstoiber/sims/Box4/hr_mhd_uniform/snapdir_009/snap_009"
global const outname = "/project/ocean2/users/jstoiber/gridded/Box4_hr_bfld_mpi"

global const center = nothing
global const WorkingBoxSize = nothing
#### for Zoom In Simulation of other cut outs #####
#global const center = vec(read_subfind(subbase, "GPOS", [0])) #kpc/h 
#global const rvir = read_subfind(subbase, "RCRI", [0])[1] #kpc/h 
#global const WorkingBoxSize = 6rvir
###################################################

global const Ngrid = 512
global const snmin = 0
global const snmax = 7
global const k = WendlandC4(3)
global const use_keys = false
global const slab_thickness_boost = 1.
global const slab_writing = 32   # for MPI.Reduce 3*512*512*32 Float32 ≈ 100 MB per call

# Calculated Parameters
global const outname = outname*"-$(Ngrid)-$(snmin)-$(snmax)"
global const num_files = snmax - snmin + 1
global const slab_thickness = max(1, slab_thickness_boost*cld(Ngrid, 8 * Threads.nthreads()))
global const h = read_header(snapbase*".0")
global const boxsize = !isnothing(WorkingBoxSize) ? WorkingBoxSize : h.boxsize
global const snmax = min(snmax,numfiles-1)
global const periodic = (boxsize == h.boxsize)

if rank == 0
	nth = Threads.nthreads()
	println(">> Running GridBFLD_mpi.jl on $nranks Tasks and  $(Threads.nthreads()) Threads per Tasks<<")
end

MPI.Barrier(comm)
	
println("Gridding Particles on Rank $rank for  $snap")
grid = zeros(Float32,3, Ngrid,Ngrid,Ngrid)
mem = sizeof(grid)/1024^2
println("Rank $(rank): Needed memory for grid: $(mem*1024) KB, $(mem) MB, $(mem/1024) GB")

for f in rank:nranks:(num_files-1)
	#### Reading particles
	snr = f + snmin
	snap = snapbase*".$snr"
	println("Reading particles on Rank $rank for $snap")
	half = boxsize / 2
	if boxsize != h.boxsize
		corner_lowerleft  = center .- half
		corner_upperright = center .+ half	
		p = read_particles_in_box(snap, ["POS", "HSML", "RHO", "MASS", "BFLD"],corner_lowerleft, corner_upperright, parttype=0, verbose=false, use_keys=use_keys)
		pos = p["POS"]
		if !isnothing(center); pos .= pos .- center .+ half; end
		hsml = p["HSML"]
		rho = p["RHO"]
		mass = p["MASS"]
		bfld = p["BFLD"]
		p = nothing
	elseif boxsize == h.boxsize
		pos = read_block(snap, "POS", parttype = 0, h = h)
		if !isnothing(center); pos .= pos .- center .+ half; end
		hsml = read_block(snap, "HSML", parttype = 0, h = h)
		rho = read_block(snap, "RHO", parttype = 0, h = h)
		mass = read_block(snap, "MASS", parttype = 0, h = h)
		bfld = read_block(snap, "BFLD", parttype = 0, h = h)
	end 
	#### Done Reading particles 
	#### Gridding Particles
	@time loop_through_particles(grid,pos,hsml,mass,rho,bfld,boxsize,periodic=periodic,slab_thickness=slab_thickness)
	### Done Gridding Particles

	MPI.Barrier(comm)
	if rank == 0
		println("Combining all grids into rank 0 grid")
	end 
end

MPI.Barrier(comm)

#Adding all rank local grids to the grid on rank 0
for k0 in 1:slab_writing:Ngrid
	ks = k0:min(k0 + slab - 1, Ngrid)
	MPI.Reduce!(view(grid, :, :, :, ks), +, comm; root=0)
end

if rank == 0
	println("Saving as $(outname).h5")
	h5open(outname*".h5", "w") do f 
		write(f, "Bx", grid[1,:,:,:])
		write(f, "By", grid[2,:,:,:])
		write(f, "Bz", grid[3,:,:,:])
	end
end

MPI.Finalize()
