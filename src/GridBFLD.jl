module GridBFLD

using SPHKernels
using GadgetIO 
using Base.Threads
using ProgressMeter

@inline function kextent(pz, hsml, boxsize, Ngrid, periodic)
    idx = Ngrid / boxsize
    uz  = pz*idx
    hu  = hsml*idx
    klo = ceil(Int, uz - hu + 0.5)
    khi = floor(Int, uz + hu + 0.5)
    if !periodic
        klo = max(klo, 1); khi = min(khi, Ngrid)
    end
    return klo, khi
end

@inline slab_of(k, T) = (k - 1) ÷ T + 1

# Slabs touched by planes klo:khi, as up to two ranges (a1:b1) and (a2:b2).
# An empty range is returned as (1, 0).
@inline function slab_ranges(klo, khi, Ngrid, T, nslabs, periodic)
    n = khi - klo + 1
    n <= 0 && return 1, 0, 1, 0
    if !periodic
        return slab_of(klo, T), slab_of(khi, T), 1, 0
    end
    n >= Ngrid && return 1, nslabs, 1, 0
    a = mod1(klo, Ngrid)
    b = a + n - 1
    if b <= Ngrid
        return slab_of(a, T), slab_of(b, T), 1, 0
    end
    a1 = slab_of(a, T)
    b2 = slab_of(b - Ngrid, T)
    # The wrapped tail and the head share a slab: list the particle once in all slabs
    b2 >= a1 && return 1, nslabs, 1, 0
    return a1, nslabs, 1, b2
end

function bin_particles(pos, hsml, boxsize, Ngrid, T, periodic)
    Np      = length(hsml)
    nslabs  = cld(Ngrid, T)
    idx     = Ngrid / boxsize
    counts  = zeros(Int64, nslabs)
    cost    = zeros(Float64, nslabs)          # rough work estimate per slab

    # pass 1: count
    for i in 1:Np
        klo, khi = kextent(pos[3,i], hsml[i], boxsize, Ngrid, periodic)
        a1, b1, a2, b2 = slab_ranges(klo, khi, Ngrid, T, nslabs, periodic)
        w = (hsml[i]*idx)^3
        for s in a1:b1; counts[s] += 1; cost[s] += w; end
        for s in a2:b2; counts[s] += 1; cost[s] += w; end
    end

    starts = Vector{Int}(undef, nslabs + 1)
    starts[1] = 1
    for s in 1:nslabs
        starts[s+1] = starts[s] + counts[s]
    end

    # pass 2: fill (Int32 indices: fine while Np < 2^31)
    list = Vector{Int32}(undef, starts[end] - 1)
    fill_at = copy(starts)
    for i in 1:Np
        klo, khi = kextent(pos[3,i], hsml[i], boxsize, Ngrid, periodic)
        a1, b1, a2, b2 = slab_ranges(klo, khi, Ngrid, T, nslabs, periodic)
        for s in a1:b1; list[fill_at[s]] = i; fill_at[s] += 1; end
        for s in a2:b2; list[fill_at[s]] = i; fill_at[s] += 1; end
    end
    return list, starts, cost
end

function deposit_slab!(grid::AbstractArray{T,4}, px, py, pz, hsml, mass, rho, ax, ay, az,
                       boxsize, kernel, kmin, kmax; periodic = true) where T
    Ngrid  = size(grid, 2)
    idx    = Ngrid / boxsize
    ux, uy = px*idx, py*idx
    uz     = pz*idx
    hu     = hsml*idx
    hu2    = hu*hu
    inv_hu = 1 / hu
    h_inv  = 1 / hsml
    fm     = mass / rho

    klo, khi = kextent(pz, hsml, boxsize, Ngrid, periodic)
    @inbounds for k = klo:khi
        kk = periodic ? mod1(k, Ngrid) : k
        (kk < kmin || kk > kmax) && continue     # plane belongs to another slab

        dz = (k - 0.5) - uz
        rz = hu2 - dz*dz
        rz < 0 && continue

        s_j = sqrt(rz)
        jlo = ceil(Int, uy - s_j + 0.5); jhi = floor(Int, uy + s_j + 0.5)
        if !periodic
            jlo = max(jlo, 1); jhi = min(jhi, Ngrid)
        end
        for j = jlo:jhi
            dy = (j - 0.5) - uy
            ry = rz - dy*dy
            ry < 0 && continue
            jj   = periodic ? mod1(j, Ngrid) : j
            d2yz = dy*dy + dz*dz

            s_i = sqrt(ry)
            ilo = ceil(Int, ux - s_i + 0.5); ihi = floor(Int, ux + s_i + 0.5)
            if !periodic
                ilo = max(ilo, 1); ihi = min(ihi, Ngrid)
            end
            ii = periodic ? mod1(ilo, Ngrid) : ilo
            for i = ilo:ihi
                ddx = (i - 0.5) - ux
                u   = sqrt(ddx*ddx + d2yz) * inv_hu
                w   = fm * kernel_value(kernel, u, h_inv) 
                grid[1, ii, jj, kk] += T(ax*w)
                grid[2, ii, jj, kk] += T(ay*w)
                grid[3, ii, jj, kk] += T(az*w)
                ii += 1
                ii > Ngrid && (ii = 1)
            end
        end
    end
end

function loop_through_particles(grid::AbstractArray{T,4}, pos::Matrix, hsml::Vector, mass::Vector, rho::Vector, bfld::Matrix, boxsize::Real, kernel; periodic::Bool = true, slab_thickness::Union{Integer,Nothing} = nothing, verbose::Bool = false) where T
    Ngrid  = size(grid, 2)
    slab_thickness = isnothing(slab_thickness) ? max(1, cld(Ngrid, 8 * Threads.nthreads())) : slab_thickness
    nslabs = cld(Ngrid, slab_thickness)

    list, starts, cost = bin_particles(pos, hsml, boxsize, Ngrid, slab_thickness, periodic)
    order   = sortperm(cost, rev = true)             # heaviest slabs first
    p       = Progress(nslabs)
    counter = Threads.Atomic{Int}(0)

    verbose && (println("Starting Gridding..."); flush(stdout))

    @sync for _ in 1:Threads.nthreads()
        Threads.@spawn begin
            while true
                n = Threads.atomic_add!(counter, 1) + 1
                n > nslabs && break

                s    = order[n]
                kmin = (s - 1)*slab_thickness + 1
                kmax = min(s*slab_thickness, Ngrid)

                if verbose
                    println("Working on slab $n (order index $s, rows $kmin:$kmax)")
                    flush(stdout)
                end

                @inbounds for m in starts[s]:(starts[s+1] - 1)
                    i = Int(list[m])
                    deposit_slab!(grid, pos[1,i], pos[2,i], pos[3,i], hsml[i], mass[i], rho[i],
                                  bfld[1,i], bfld[2,i], bfld[3,i], boxsize, kernel,
                                  kmin, kmax; periodic = periodic)
                end
                next!(p)
            end
        end
    end
end

function loop_through_files(basename::String, grid::AbstractArray{T,4}, snmin::Integer, snmax::Integer, boxsize::Real, k; center::Union{Nothing, Vector} = nothing, padding::Real = 200, slab_thickness::Integer = 0, use_keys::Bool = false, periodic::Bool = true, verbose::Bool = false) where T
	for sn in snmin:snmax
		snap = basename*".$sn"
		h = read_header(snap)
		println("Griding particles in $snap")
        flush(stdout)
		half = boxsize / 2
		if boxsize != h.boxsize
			isnothing(center) && error("center required when boxsize != snapshot boxsize")
			corner_lowerleft  = center .- half .- padding 
			corner_upperright = center .+ half .+ padding
			p = read_particles_in_box(snap, ["POS", "HSML", "RHO", "MASS", "BFLD"],corner_lowerleft, corner_upperright, parttype=0, verbose=false, use_keys=use_keys)
			pos = p["POS"]
			if !isnothing(center); pos .= pos .- center .+ half; end
			hsml = p["HSML"]
			rho = p["RHO"]
			mass = p["MASS"]
			bfld = p["BFLD"]
			p = nothing
            println("Done with reading $snap")
            flush(stdout)
		elseif boxsize == h.boxsize
			pos = read_block(snap, "POS", parttype = 0, h = h)
			if !isnothing(center); pos .= pos .- center .+ half; end
			hsml = read_block(snap, "HSML", parttype = 0, h = h)
			rho = read_block(snap, "RHO", parttype = 0, h = h)
			mass = read_block(snap, "MASS", parttype = 0, h = h)
			bfld = read_block(snap, "BFLD", parttype = 0, h = h)
		end 
		loop_through_particles(grid,pos,hsml,mass,rho,bfld,boxsize,k,periodic=periodic,slab_thickness=slab_thickness, verbose = verbose)
	end
end

export loop_through_particles
export loop_through_files
export WendlandC4, WendlandC6, WendlandC2, WendlandC8
export Cubic, Quintic

end # module GridBFLD
