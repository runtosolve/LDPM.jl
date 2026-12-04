# ---------------------------------------------------------------------------
# Particle placement, Delaunay tetrahedralization and LDPM facet tessellation
# ---------------------------------------------------------------------------

"""
    Box(lo, hi)
    Box(Lx, Ly, Lz)

Axis-aligned prismatic specimen domain.
"""
struct Box
    lo::Vec3
    hi::Vec3
end
Box(Lx::Real, Ly::Real, Lz::Real) = Box(zero(Vec3), Vec3(Lx, Ly, Lz))
Base.size(b::Box) = b.hi - b.lo
volume(b::Box) = prod(size(b))

"""
    aggregate_volume_fraction(; c, w_c, ρc=3150.0, ρw=1000.0, air=0.0)

Volume fraction of aggregate in a concrete mix with cement content `c` and
water content `w_c * c` (both kg/m³), cement density `ρc`, water density `ρw`
and entrained-air volume fraction `air`:  `va = 1 − c/ρc − (w/c) c/ρw − air`.
"""
aggregate_volume_fraction(; c, w_c, ρc = 3150.0, ρw = 1000.0, air = 0.0) =
    1 - c / ρc - w_c * c / ρw - air

"""
    particle_diameters(V, d0, da; va, nF=0.5, rng=Random.default_rng())

Generate the list of spherical particle diameters (sorted descending) that fill
the volume `V` of a specimen with aggregate volume fraction `va`, following the
Fuller-type sieve curve `F(d) = (d/da)^nF` between the minimum simulated size
`d0` and the maximum aggregate size `da` (LDPM-I, Section 2.1). Only the
fraction `1 − (d0/da)^nF` of the aggregate volume is represented explicitly.
"""
function particle_diameters(V, d0, da; va, nF = 0.5, rng = Random.default_rng())
    d0 < da || throw(ArgumentError("d0 must be smaller than da"))
    q = 3 - nF
    Vpar = V * va * (1 - (d0 / da)^nF)
    c = 1 - (d0 / da)^q
    ds = Float64[]
    vsum = 0.0
    while vsum < Vpar
        P = rand(rng)
        d = d0 * (1 - P * c)^(-1 / q)
        push!(ds, d)
        vsum += π / 6 * d^3
    end
    while vsum > Vpar && !isempty(ds)
        vsum -= π / 6 * ds[end]^3
        pop!(ds)
    end
    sort!(ds, rev = true)
    return ds
end

"""
    box_surface_nodes(box, h; rng, jitter=0.25) -> Vector{Vec3}

Nodes discretizing the external surface of a prismatic specimen: the 8
vertices, nodes along the 12 edges and a jittered grid on the 6 faces, with
nominal spacing `h` (LDPM-I recommends `h = 1.5 d0`). The jitter is limited so
that surface nodes stay at least `1.1 d0` apart, as required in LDPM-I
Section 2.2. Surface nodes are zero-diameter particles that carry a fictitious
diameter `1.1 d0` during placement and tessellation, as in the NU-FreeCAD
preprocessor.
"""
function box_surface_nodes(box::Box, h; rng = Random.default_rng(), jitter = 0.13)
    lo, hi = box.lo, box.hi
    L = hi - lo
    pts = Vec3[]
    # vertices
    for ix in (0, 1), iy in (0, 1), iz in (0, 1)
        push!(pts, lo + Vec3(ix * L[1], iy * L[2], iz * L[3]))
    end
    # edges
    for ax in 1:3
        n = max(1, round(Int, L[ax] / h))
        o1, o2 = (ax % 3) + 1, ((ax + 1) % 3) + 1
        for s1 in (0, 1), s2 in (0, 1), i in 1:(n - 1)
            p = zeros(MVector{3,Float64})
            p[ax] = lo[ax] + i / n * L[ax]
            p[o1] = lo[o1] + s1 * L[o1]
            p[o2] = lo[o2] + s2 * L[o2]
            push!(pts, Vec3(p))
        end
    end
    # faces (jittered grid)
    for ax in 1:3
        o1, o2 = (ax % 3) + 1, ((ax + 1) % 3) + 1
        n1 = max(1, round(Int, L[o1] / h))
        n2 = max(1, round(Int, L[o2] / h))
        h1, h2 = L[o1] / n1, L[o2] / n2
        for s in (0, 1), i in 1:(n1 - 1), j in 1:(n2 - 1)
            p = zeros(MVector{3,Float64})
            p[ax] = lo[ax] + s * L[ax]
            p[o1] = lo[o1] + i * h1 + jitter * h1 * (2rand(rng) - 1)
            p[o2] = lo[o2] + j * h2 + jitter * h2 * (2rand(rng) - 1)
            push!(pts, Vec3(p))
        end
    end
    return pts
end

# simple uniform grid for neighbour queries during particle placement
struct CellGrid
    lo::Vec3
    h::Float64
    n::NTuple{3,Int}
    cells::Dict{NTuple{3,Int},Vector{Int}}
end
function CellGrid(box::Box, h)
    L = size(box)
    n = ntuple(i -> max(1, ceil(Int, L[i] / h)), 3)
    CellGrid(box.lo, h, n, Dict{NTuple{3,Int},Vector{Int}}())
end
@inline cellindex(g::CellGrid, x::Vec3) =
    ntuple(i -> clamp(floor(Int, (x[i] - g.lo[i]) / g.h), 0, g.n[i] - 1), 3)
function Base.push!(g::CellGrid, x::Vec3, id::Int)
    push!(get!(g.cells, cellindex(g, x), Int[]), id)
end
function neighbours(f, g::CellGrid, x::Vec3)
    c = cellindex(g, x)
    for dx in -1:1, dy in -1:1, dz in -1:1
        ids = get(g.cells, (c[1] + dx, c[2] + dy, c[3] + dz), nothing)
        ids === nothing && continue
        for id in ids
            f(id) || return false
        end
    end
    return true
end

"""
    place_particles(box, ds, surface, d0; offset=0.2*d0, rng, maxtries=10_000)
        -> (X::Vector{Vec3}, d::Vector{Float64})

Random sequential placement of spheres of diameters `ds` (largest first)
inside `box`, avoiding overlap with each other (minimum surface gap `offset`)
and with the surface nodes `surface`, which carry a fictitious diameter
`1.1 d0` as in the NU-FreeCAD preprocessor. Returns all node coordinates,
surface nodes first, and the associated diameters.
"""
function place_particles(box::Box, ds, surface::Vector{Vec3}, d0;
                         offset = 0.2 * d0, rng = Random.default_rng(), maxtries = 10_000)
    dsurf = 1.1 * d0
    X = copy(surface)
    d = fill(dsurf, length(surface))
    dmax = isempty(ds) ? d0 : maximum(ds)
    grid = CellGrid(box, dmax + offset + 1e-9)
    for (i, x) in enumerate(X)
        push!(grid, x, i)
    end
    lo, hi = box.lo, box.hi
    for dp in ds
        placed = false
        for _ in 1:maxtries
            x = Vec3(ntuple(k -> lo[k] + dp / 2 + rand(rng) * (hi[k] - lo[k] - dp), 3))
            ok = neighbours(grid, x) do j
                norm(X[j] - x) >= (dp + d[j]) / 2 + offset
            end
            ok || continue
            push!(X, x); push!(d, dp); push!(grid, x, length(X))
            placed = true
            break
        end
        placed || error("could not place particle of diameter $dp after $maxtries attempts; " *
                        "reduce the aggregate volume fraction or the particle offset")
    end
    return X, d
end

"""
    LDPMMesh

Lattice geometry: node coordinates `X`, particle diameters `d`, Delaunay
tetrahedra `tets` (4 × ntets), and per-facet data (12 facets per tetrahedron,
ordered as in the NU-FreeCAD preprocessor):

* `fi`, `fj` — the two nodes connected by the facet (tetrahedron edge)
* `ftet` — owning tetrahedron
* `area` — area projected on the plane orthogonal to the edge
* `ℓ` — edge length
* `center` — facet centroid
* `n`, `m`, `l` — local frame (`n` along the edge from `fi` to `fj`)
* `verts` — the three facet vertices (tet point, face point, edge point)

plus the polyhedral-cell volume `Vcell` and lumped diagonal rotational inertia
per unit density `Icell` of every node, and `surface` flags.
"""
struct LDPMMesh
    X::Vector{Vec3}
    d::Vector{Float64}
    tets::Matrix{Int}
    fi::Vector{Int}
    fj::Vector{Int}
    ftet::Vector{Int}
    area::Vector{Float64}
    ℓ::Vector{Float64}
    center::Vector{Vec3}
    n::Vector{Vec3}
    m::Vector{Vec3}
    l::Vector{Vec3}
    verts::Vector{NTuple{3,Vec3}}
    Vcell::Vector{Float64}
    Icell::Vector{Vec3}
    surface::BitVector
end

nnodes(mesh::LDPMMesh) = length(mesh.X)
ntets(mesh::LDPMMesh) = size(mesh.tets, 2)
nfacets(mesh::LDPMMesh) = length(mesh.fi)

tet_volume(a::Vec3, b::Vec3, c::Vec3, d::Vec3) = dot(b - a, cross(c - a, d - a)) / 6

"""
    delaunay_tets(X; vtol=1e-10) -> Matrix{Int}

Delaunay tetrahedralization of the node set (Qhull). Tetrahedra are oriented
with positive volume; degenerate ones (volume below `vtol` × mean) are
removed.
"""
function delaunay_tets(X::Vector{Vec3}; vtol = 1e-10)
    P = Matrix{Float64}(undef, 3, length(X))
    for (i, x) in enumerate(X)
        P[:, i] .= x
    end
    T = Matrix{Int}(delaunay(P))
    vols = [tet_volume(X[T[1, k]], X[T[2, k]], X[T[3, k]], X[T[4, k]]) for k in 1:size(T, 2)]
    for k in 1:size(T, 2)
        if vols[k] < 0
            T[3, k], T[4, k] = T[4, k], T[3, k]
            vols[k] = -vols[k]
        end
    end
    keep = vols .> vtol * mean(vols)
    return T[:, keep]
end

# facet bookkeeping (preprocessor convention): local edges and faces
const TET_EDGES = ((1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4))
const TET_FACES = ((2, 3, 4), (1, 3, 4), (1, 2, 4), (1, 2, 3))
# (edge, face) pairs for the 12 facets, in NU-FreeCAD order
const TET_FACETS = ((1, 3), (1, 4), (2, 2), (2, 4), (3, 2), (3, 3),
                    (4, 1), (4, 4), (5, 1), (5, 3), (6, 1), (6, 2))

@inline function tangent_frame(n::Vec3)
    a = abs(n[1]) < 0.9 ? Vec3(1, 0, 0) : Vec3(0, 1, 0)
    m = normalize(cross(n, a))
    l = cross(n, m)
    return m, l
end

# inertia (per unit density) of tetrahedron (o; a, b, c) about vertex o:
# ∫ x_p x_q dV = V/20 (Σ r_i,p r_i,q + (Σ r_i,p)(Σ r_i,q)),  I = ∫(|r|²δ − r rᵀ)
@inline function subtet_inertia_diag(o::Vec3, a::Vec3, b::Vec3, c::Vec3)
    ra, rb, rc = a - o, b - o, c - o
    V = abs(dot(ra, cross(rb, rc))) / 6
    s = ra + rb + rc
    J = (ra .* ra + rb .* rb + rc .* rc + s .* s) * (V / 20)   # ∫x², ∫y², ∫z²
    return Vec3(J[2] + J[3], J[1] + J[3], J[1] + J[2])
end

"""
    tessellate(X, d, tets; surface=falses(length(X))) -> LDPMMesh

LDPM tessellation of a Delaunay tetrahedralization (LDPM-I, Section 2.2):
for every tetrahedron, edge points are placed midway between the particle
surfaces along each edge, face points and the tet point are built from them,
and the 12 triangular facets (tet point, face point, edge point) are projected
onto the plane orthogonal to the corresponding edge.
"""
function tessellate(X::Vector{Vec3}, d::Vector{Float64}, tets::Matrix{Int};
                    surface = falses(length(X)))
    nt = size(tets, 2)
    nf = 12nt
    fi = Vector{Int}(undef, nf); fj = similar(fi); ftet = similar(fi)
    area = Vector{Float64}(undef, nf); ℓ = similar(area)
    center = Vector{Vec3}(undef, nf); n = similar(center); m = similar(center); l = similar(center)
    verts = Vector{NTuple{3,Vec3}}(undef, nf)
    Vcell = zeros(length(X))
    Icell = fill(zero(Vec3), length(X))

    E = MVector{6,Vec3}(undef)
    F = MVector{4,Vec3}(undef)
    Tpt = MVector{4,Vec3}(undef)
    for k in 1:nt
        P = ntuple(i -> X[tets[i, k]], 4)
        D = ntuple(i -> d[tets[i, k]], 4)
        # edge points: midpoint of the gap between the two spheres
        for (e, (a, b)) in enumerate(TET_EDGES)
            v = P[a] - P[b]
            L = norm(v)
            gap = (L - D[a] / 2 - D[b] / 2) / 2
            E[e] = P[b] + v / L * (D[b] / 2 + gap)
        end
        # face points
        for (f, face) in enumerate(TET_FACES)
            acc = zero(Vec3)
            for vtx in face
                others = filter(!=(vtx), face)
                e = findfirst(==(Tuple(others)), TET_EDGES)
                v = P[vtx] - E[e]
                L = norm(v)
                acc += E[e] + v / L * (L - D[vtx] / 2) / 2
            end
            F[f] = acc / 3
        end
        # tet point
        acc = zero(Vec3)
        for vtx in 1:4
            f = findfirst(face -> !(vtx in face), TET_FACES)
            v = P[vtx] - F[f]
            L = norm(v)
            acc += F[f] + v / L * (L - D[vtx] / 2) / 2
        end
        T = acc / 4
        # facets
        for (q, (e, f)) in enumerate(TET_FACETS)
            a, b = TET_EDGES[e]
            ia, ib = tets[a, k], tets[b, k]
            idx = 12(k - 1) + q
            A, B, C = T, F[f], E[e]
            nt0 = cross(B - A, C - A)
            atrue = norm(nt0) / 2
            ne = P[b] - P[a]
            L = norm(ne)
            ne /= L
            if dot(nt0, ne) < 0
                B, C = C, B
                nt0 = -nt0
            end
            fi[idx] = ia; fj[idx] = ib; ftet[idx] = k
            area[idx] = abs(dot(nt0 / (2atrue), ne)) * atrue
            ℓ[idx] = L
            center[idx] = (A + B + C) / 3
            n[idx] = ne
            m[idx], l[idx] = tangent_frame(ne)
            verts[idx] = (A, B, C)
            Vcell[ia] += abs(tet_volume(P[a], A, B, C))
            Vcell[ib] += abs(tet_volume(P[b], A, B, C))
            Icell[ia] += subtet_inertia_diag(P[a], A, B, C)
            Icell[ib] += subtet_inertia_diag(P[b], A, B, C)
        end
    end
    return LDPMMesh(X, d, tets, fi, fj, ftet, area, ℓ, center, n, m, l, verts,
                    Vcell, Icell, BitVector(surface))
end

"""
    generate_box_mesh(box, d0, da; va, nF=0.5, surface_spacing=1.5*d0,
                      offset=0.2*d0, rng=Random.default_rng()) -> LDPMMesh

Build a complete LDPM lattice for a prismatic specimen: Fuller-curve particle
sizes, surface nodes, random sequential placement, Delaunay tetrahedralization
and facet tessellation.
"""
function generate_box_mesh(box::Box, d0, da; va, nF = 0.5, surface_spacing = 1.5 * d0,
                           offset = 0.2 * d0, rng = Random.default_rng())
    ds = particle_diameters(volume(box), d0, da; va, nF, rng)
    surf = box_surface_nodes(box, surface_spacing; rng)
    X, d = place_particles(box, ds, surf, d0; offset, rng)
    tets = delaunay_tets(X)
    surface = falses(length(X)); surface[1:length(surf)] .= true
    return tessellate(X, d, tets; surface)
end
