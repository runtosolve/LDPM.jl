# ---------------------------------------------------------------------------
# Assembled model: kinematics, lumped inertia, boundary conditions
# ---------------------------------------------------------------------------

"""
    Constraint(nodes, dof, velocity)

Prescribed velocity history `velocity(t)` on degree of freedom `dof`
(1–3 translations, 4–6 rotations) of `nodes`. A fixed support is a constraint
with zero velocity.
"""
struct Constraint
    nodes::Vector{Int}
    dof::Int
    velocity::Function
end

"""
    LDPMModel(mesh, material)

Lattice model with nodal translations `u`, rotations `θ`, velocities `v`,
angular velocities `ω`, lumped masses and rotational inertias, facet states and
boundary conditions.
"""
mutable struct LDPMModel
    mesh::LDPMMesh
    mat::LDPMMaterial
    state::Vector{FacetState}
    u::Vector{Vec3}
    θ::Vector{Vec3}
    v::Vector{Vec3}
    ω::Vector{Vec3}
    f::Vector{Vec3}        # net force on nodes (internal + external)
    mom::Vector{Vec3}      # net moment on nodes
    fext::Vector{Vec3}     # external nodal forces
    mext::Vector{Vec3}     # external nodal moments
    mass::Vector{Float64}
    inertia::Vector{Vec3}
    V0::Vector{Float64}    # initial tetrahedron volumes
    εV::Vector{Float64}    # tetrahedron volumetric strains
    constraints::Vector{Constraint}
    reactions::Vector{Float64}
    t::Float64
    step::Int
end

function LDPMModel(mesh::LDPMMesh, mat::LDPMMaterial)
    N = nnodes(mesh)
    z = fill(zero(Vec3), N)
    V0 = [tet_volume(mesh.X[mesh.tets[1, k]], mesh.X[mesh.tets[2, k]],
                     mesh.X[mesh.tets[3, k]], mesh.X[mesh.tets[4, k]]) for k in 1:ntets(mesh)]
    LDPMModel(mesh, mat, [FacetState() for _ in 1:nfacets(mesh)],
              copy(z), copy(z), copy(z), copy(z), copy(z), copy(z), copy(z), copy(z),
              mat.ρ .* mesh.Vcell, mat.ρ .* mesh.Icell, V0, zeros(ntets(mesh)),
              Constraint[], Float64[], 0.0, 0)
end

"""
    nodes_where(model_or_mesh, predicate) -> Vector{Int}

Indices of nodes whose coordinates satisfy `predicate(x::Vec3)`.
"""
nodes_where(mesh::LDPMMesh, pred) = findall(pred, mesh.X)
nodes_where(model::LDPMModel, pred) = nodes_where(model.mesh, pred)

"""
    fix!(model, nodes, dofs...) -> Constraint

Fix the given degrees of freedom (1–3 translations, 4–6 rotations; default all
six) of `nodes`. Returns the constraint for the last dof, usable with
[`reaction`](@ref).
"""
function fix!(model::LDPMModel, nodes, dofs...)
    isempty(dofs) && (dofs = (1, 2, 3, 4, 5, 6))
    local c
    for dof in dofs
        c = Constraint(collect(Int, nodes), dof, _zero_velocity)
        push!(model.constraints, c)
        push!(model.reactions, 0.0)
    end
    return c
end
_zero_velocity(t) = 0.0

"""
    prescribe!(model, nodes, dof, velocity) -> Constraint

Prescribe the velocity history `velocity(t)` on `dof` of `nodes`.
"""
function prescribe!(model::LDPMModel, nodes, dof::Int, velocity)
    c = Constraint(collect(Int, nodes), dof, velocity)
    push!(model.constraints, c)
    push!(model.reactions, 0.0)
    return c
end

"Total reaction (force or moment) currently carried by constraint `c`."
function reaction(model::LDPMModel, c::Constraint)
    i = findfirst(==(c), model.constraints)
    i === nothing && error("constraint not registered with this model")
    return model.reactions[i]
end

kinetic_energy(m::LDPMModel) =
    0.5 * sum(m.mass[i] * dot(m.v[i], m.v[i]) + dot(m.inertia[i] .* m.ω[i], m.ω[i]) for i in 1:length(m.v))
internal_work(m::LDPMModel) = sum(s.Wint for s in m.state)
dissipated_energy(m::LDPMModel) = sum(s.DE for s in m.state)

"""
    facet_strain(model, k) -> Vec3

Facet strain `(εN, εM, εL)` from the rigid-body kinematics of the two nodes,
LDPM-I Eq. (2): `ε = Pᵀ [[u]] / ℓ` with
`[[u]] = uJ + θJ × cJ − uI − θI × cI`.
"""
@inline function facet_strain(model::LDPMModel, k::Int)
    mesh = model.mesh
    i, j = mesh.fi[k], mesh.fj[k]
    ci = mesh.center[k] - mesh.X[i]
    cj = mesh.center[k] - mesh.X[j]
    Δ = (model.u[j] + cross(model.θ[j], cj)) - (model.u[i] + cross(model.θ[i], ci))
    return Vec3(dot(mesh.n[k], Δ), dot(mesh.m[k], Δ), dot(mesh.l[k], Δ)) / mesh.ℓ[k]
end

"""
    update_volumetric_strain!(model)

Tetrahedron volumetric strains `εV = (V − V0) / (3 V0)` from the current nodal
positions (rotations neglected). LDPM-I prints `(V − V0)/V0`, but the
microplane-consistent `1/3` factor is what Project Chrono and the other
implementations benchmarked by Lale et al. (2026) use.
"""
function update_volumetric_strain!(model::LDPMModel)
    mesh = model.mesh; T = mesh.tets
    @inbounds Threads.@threads for k in 1:ntets(mesh)
        a, b, c, d = T[1, k], T[2, k], T[3, k], T[4, k]
        V = tet_volume(mesh.X[a] + model.u[a], mesh.X[b] + model.u[b],
                       mesh.X[c] + model.u[c], mesh.X[d] + model.u[d])
        model.εV[k] = (V - model.V0[k]) / (3model.V0[k])
    end
    return model
end

"""
    compute_forces!(model; update_state=true)

Evaluate all facet tractions from the current kinematics and accumulate nodal
forces and moments (LDPM-I Eq. 4). With `update_state=true` the facet internal
variables are advanced (one load step).
"""
function compute_forces!(model::LDPMModel; update_state::Bool = true)
    mesh = model.mesh; mat = model.mat
    N = nnodes(mesh); nf = nfacets(mesh)
    update_volumetric_strain!(model)
    nth = Threads.nthreads()
    fb = [fill(zero(Vec3), N) for _ in 1:nth]
    mb = [fill(zero(Vec3), N) for _ in 1:nth]
    chunks = collect(Iterators.partition(1:nf, cld(nf, nth)))
    Threads.@threads :static for ci in 1:length(chunks)
        fl = fb[ci]; ml = mb[ci]
        @inbounds for k in chunks[ci]
            i, j = mesh.fi[k], mesh.fj[k]
            ε = facet_strain(model, k)
            σ, s = facet_update(mat, model.state[k], ε, mesh.ℓ[k], model.εV[mesh.ftet[k]], mesh.area[k])
            update_state && (model.state[k] = s)
            F = mesh.area[k] * (σ[1] * mesh.n[k] + σ[2] * mesh.m[k] + σ[3] * mesh.l[k])
            ci_ = mesh.center[k] - mesh.X[i]
            cj_ = mesh.center[k] - mesh.X[j]
            fl[i] += F;  ml[i] += cross(ci_, F)
            fl[j] -= F;  ml[j] -= cross(cj_, F)
        end
    end
    @inbounds for i in 1:N
        f = model.fext[i]; mm = model.mext[i]
        for t in 1:nth
            f += fb[t][i]; mm += mb[t][i]
        end
        model.f[i] = f; model.mom[i] = mm
    end
    return model
end
