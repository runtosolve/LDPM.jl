# ---------------------------------------------------------------------------
# Chrono Workbench import and VTK export
# ---------------------------------------------------------------------------

function _read_rows(path)
    rows = Vector{Vector{Float64}}()
    for line in eachline(path)
        s = strip(line)
        (isempty(s) || startswith(s, "/") || startswith(s, "#") || startswith(s, "*")) && continue
        push!(rows, parse.(Float64, split(s)))
    end
    return rows
end

"""
    read_chrono_mesh(dir, name) -> LDPMMesh

Read an LDPM geometry written by the NU-FreeCAD / Chrono Workbench
preprocessor (`<name>-data-nodes.dat`, `-tets.dat`, `-facets.dat`,
`-facetsVertices.dat`, optional `-particles.dat`). Node and facet numbering in
the files is zero-based.
"""
function read_chrono_mesh(dir::AbstractString, name::AbstractString)
    nodes = _read_rows(joinpath(dir, "$name-data-nodes.dat"))
    tets = _read_rows(joinpath(dir, "$name-data-tets.dat"))
    facets = _read_rows(joinpath(dir, "$name-data-facets.dat"))
    vrows = _read_rows(joinpath(dir, "$name-data-facetsVertices.dat"))
    X = [Vec3(r[1], r[2], r[3]) for r in nodes]
    N = length(X)
    T = Matrix{Int}(undef, 4, length(tets))
    for (k, r) in enumerate(tets)
        T[:, k] .= Int.(r[1:4]) .+ 1
    end
    V = [Vec3(r[1], r[2], r[3]) for r in vrows]
    d = fill(NaN, N)
    pfile = joinpath(dir, "$name-data-particles.dat")
    if isfile(pfile)
        for r in _read_rows(pfile)
            length(r) >= 5 && (d[Int(r[1]) + 1] = r[5])
        end
    end
    nf = length(facets)
    fi = Vector{Int}(undef, nf); fj = similar(fi); ftet = similar(fi)
    area = Vector{Float64}(undef, nf); ℓ = similar(area)
    center = Vector{Vec3}(undef, nf); n = similar(center); m = similar(center); l = similar(center)
    verts = Vector{NTuple{3,Vec3}}(undef, nf)
    Vcell = zeros(N); Icell = fill(zero(Vec3), N)
    for (k, r) in enumerate(facets)
        tet = Int(r[1]) + 1
        q = (k - 1) % 12 + 1
        e = TET_FACETS[q][1]
        a, b = TET_EDGES[e]
        ia, ib = T[a, tet], T[b, tet]
        fi[k] = ia; fj[k] = ib; ftet[k] = tet
        area[k] = r[6]
        center[k] = Vec3(r[7], r[8], r[9])
        n[k] = Vec3(r[10], r[11], r[12]); m[k] = Vec3(r[13], r[14], r[15]); l[k] = Vec3(r[16], r[17], r[18])
        ℓ[k] = norm(X[ib] - X[ia])
        A, B, C = V[Int(r[2]) + 1], V[Int(r[3]) + 1], V[Int(r[4]) + 1]
        verts[k] = (A, B, C)
        Vcell[ia] += abs(tet_volume(X[ia], A, B, C)); Vcell[ib] += abs(tet_volume(X[ib], A, B, C))
        Icell[ia] += subtet_inertia_diag(X[ia], A, B, C); Icell[ib] += subtet_inertia_diag(X[ib], A, B, C)
    end
    # surface nodes: nodes on the convex hull are not identified by the files;
    # mark nodes with no particle diameter (fictitious surface nodes) if available
    surface = BitVector(isnan.(d) .| (d .== 0))
    return LDPMMesh(X, d, T, fi, fj, ftet, area, ℓ, center, n, m, l, verts, Vcell, Icell, surface)
end

"""
    write_vtk(prefix, model)

Write `prefix_particles.vtk` (nodes with displacement, rotation and velocity;
tetrahedra) and `prefix_facets.vtk` (facet triangles with normal stress,
shear stress and crack opening) in legacy ASCII VTK format for ParaView.
"""
function write_vtk(prefix::AbstractString, model::LDPMModel)
    mesh = model.mesh
    open(prefix * "_particles.vtk", "w") do io
        println(io, "# vtk DataFile Version 2.0\nLDPM.jl particles\nASCII\nDATASET UNSTRUCTURED_GRID")
        println(io, "POINTS ", nnodes(mesh), " double")
        for (i, x) in enumerate(mesh.X)
            @printf(io, "%.9g %.9g %.9g\n", x[1] + model.u[i][1], x[2] + model.u[i][2], x[3] + model.u[i][3])
        end
        nt = ntets(mesh)
        println(io, "CELLS ", nt, " ", 5nt)
        for k in 1:nt
            println(io, "4 ", join(mesh.tets[:, k] .- 1, " "))
        end
        println(io, "CELL_TYPES ", nt)
        for _ in 1:nt; println(io, 10); end
        println(io, "POINT_DATA ", nnodes(mesh))
        for (name, arr) in (("displacement", model.u), ("rotation", model.θ), ("velocity", model.v))
            println(io, "VECTORS ", name, " double")
            for a in arr
                @printf(io, "%.9g %.9g %.9g\n", a[1], a[2], a[3])
            end
        end
        println(io, "SCALARS diameter double 1\nLOOKUP_TABLE default")
        for dd in mesh.d; println(io, isnan(dd) ? 0.0 : dd); end
        println(io, "CELL_DATA ", nt)
        println(io, "SCALARS volumetric_strain double 1\nLOOKUP_TABLE default")
        for e in model.εV; println(io, e); end
    end
    open(prefix * "_facets.vtk", "w") do io
        nf = nfacets(mesh)
        println(io, "# vtk DataFile Version 2.0\nLDPM.jl facets\nASCII\nDATASET UNSTRUCTURED_GRID")
        println(io, "POINTS ", 3nf, " double")
        for v in mesh.verts, p in v
            @printf(io, "%.9g %.9g %.9g\n", p[1], p[2], p[3])
        end
        println(io, "CELLS ", nf, " ", 4nf)
        for k in 1:nf
            println(io, "3 ", 3(k - 1), " ", 3(k - 1) + 1, " ", 3(k - 1) + 2)
        end
        println(io, "CELL_TYPES ", nf)
        for _ in 1:nf; println(io, 5); end
        println(io, "CELL_DATA ", nf)
        for (name, f) in (("sigma_N", s -> s.σ[1]), ("sigma_T", s -> hypot(s.σ[2], s.σ[3])),
                          ("crack_opening", s -> s.w), ("eps_N", s -> s.ε[1]), ("dissipated_energy", s -> s.DE))
            println(io, "SCALARS ", name, " double 1\nLOOKUP_TABLE default")
            for s in model.state; println(io, f(s)); end
        end
    end
    return prefix
end
