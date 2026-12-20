#Input and Output 
snapbase = /project/ocean2/users/jstoiber/sims/Box4/hr_mhd_uniform/snapdir_009/snap_009
# GridBFLD.jl will add Ngrid, snmin, snmax and WorkingBoxSize to the output name
outname = /project/ocean2/users/jstoiber/gridded/Box4_hr_mhd_bturb_009

# subsnapshot range
snmin = 0
snmax = 7

# Gridsize 
Ngrid = 216

# Used kernel from SPHKernels.jl (WendlandC2, WendlandC4, WendlandC6, WendlandC8, Cubic, Quintic)
k = WendlandC6

# Readin using key files (recommended for zoom-in simulation/using WorkingBoxSize) 
use_keys = false

# The loops through the grid in slabs to avoid multiple threads calling the same grid cell. The default slab thickness is Int(ceil(max(1, slab_thickness_boost*cld(Ngrid, 8*nthreads())))), i.e. the parameter below varies the thickness of each clab.
slab_thickness_boost = 1.

# To calculate the grid only for a subvolume of the whole simulation 
# Set them to -1 for "nothing"
xcenter = -1
ycenter = -1
zcenter = -1
WorkingBoxSize = -1

# Turn on if the simulation is a zoom-in simulation and should read "center" and "WorkingBoxSize" from a subfind output 
zoomin = false

# The following are only used if zoomin is true
# Factor multiplying "RCRI" to calculate "WorkingBoxSize" for Zoom-In Simulations 
rvir_factor = 6
subbase = ""
