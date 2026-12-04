# ---------------------------------------------------------------------------
# Elastic stiffness, mass matrix, static solution and time-step estimate
# ---------------------------------------------------------------------------

# facet compatibility rows: ε_c = (p_c·u_I' ... ) with B_I = [p_c ; c_I × p_c]/ℓ
@inline function facet_B(mesh::LDPMMesh, k::Int)
    i, j = mesh.fi[k], mesh.fj[k]
    ci = mesh.center[k] - mesh.X[i]
    cj = mesh.center[k] - mesh.X[j]
    ℓ = mesh.ℓ[k]
    BI = MMatrix{3,6,Float64}(undef); BJ = MMatrix{3,6,Float64}(undef)
    for (c, p) in enumerate((mesh.n[k], mesh.m[k], mesh.l[k]))
        BI[c, 1:3] = p / ℓ;  BI[c, 4:6] = cross(ci, p) / ℓ
        BJ[c, 1:3] = p / ℓ;  BJ[c, 4:6] = cross(cj, p) / ℓ
    end
    return SMatrix(BI), SMatrix(BJ)
end

"""
    assemble_stiffness(mesh, mat) -> SparseMatrixCSC

Global elastic stiffness matrix (6 dofs per node, ordered
`[ux uy uz θx θy θz]` node by node), `K = Σ_k A_k ℓ_k Bᵀ E B` with
`E = E0 diag(1, α, α)`.
"""
function assemble_stiffness(mesh::LDPMMesh, mat::LDPMMaterial)
    nf = nfacets(mesh)
    I = Vector{Int}(undef, 144nf); J = similar(I); V = Vector{Float64}(undef, 144nf)
    D = SDiagonal(mat.E0, mat.α * mat.E0, mat.α * mat.E0)
    p = 0
    @inbounds for k in 1:nf
        BI, BJ = facet_B(mesh, k)
        B = hcat(-BI, BJ)                       # 3 × 12
        Ke = (mesh.area[k] * mesh.ℓ[k]) * (B' * D * B)
        dofs = ntuple(q -> q <= 6 ? 6(mesh.fi[k] - 1) + q : 6(mesh.fj[k] - 1) + q - 6, 12)
        for a in 1:12, b in 1:12
            p += 1
            I[p] = dofs[a]; J[p] = dofs[b]; V[p] = Ke[a, b]
        end
    end
    n = 6nnodes(mesh)
    return sparse(I, J, V, n, n)
end

"Diagonal (lumped) mass matrix consistent with [`LDPMModel`](@ref)."
function assemble_mass(mesh::LDPMMesh, mat::LDPMMaterial)
    N = nnodes(mesh)
    M = Vector{Float64}(undef, 6N)
    for i in 1:N
        M[6i-5:6i-3] .= mat.ρ * mesh.Vcell[i]
        M[6i-2:6i] .= mat.ρ * mesh.Icell[i]
    end
    return Diagonal(M)
end

"""
    static_solve!(model; prescribed=[], forces=Dict()) -> (u, θ, reactions)

Linear elastic static solution `K u = f`. `prescribed` is a vector of
`(nodes, dof, value)` tuples (fixed dofs are value 0); the model's registered
constraints are also applied with their velocity evaluated at `t = 1`
interpreted as a displacement. `forces` maps node index to a `Vec3` force.
The nodal displacements and rotations of the model are overwritten and the
facet states are updated from the solution. Returns the per-prescribed-set
reactions in the order given.
"""
function static_solve!(model::LDPMModel; prescribed = Tuple{Any,Int,Float64}[], forces = Dict{Int,Vec3}())
    mesh = model.mesh
    K = assemble_stiffness(mesh, model.mat)
    n = size(K, 1)
    up = zeros(n); isp = falses(n)
    sets = Vector{Vector{Int}}()
    for c in model.constraints
        d = [6(i - 1) + c.dof for i in c.nodes]
        up[d] .= c.velocity(1.0); isp[d] .= true
        push!(sets, d)
    end
    for (nodes, dof, val) in prescribed
        d = [6(i - 1) + dof for i in nodes]
        up[d] .= val; isp[d] .= true
        push!(sets, d)
    end
    f = zeros(n)
    for (i, F) in forces
        f[6i-5:6i-3] .+= F
    end
    for i in 1:nnodes(mesh)
        f[6i-5:6i-3] .+= model.fext[i]
        f[6i-2:6i] .+= model.mext[i]
    end
    free = findall(!, isp); pre = findall(isp)
    u = copy(up)
    u[free] = K[free, free] \ (f[free] - K[free, pre] * up[pre])
    r = K * u - f
    for i in 1:nnodes(mesh)
        model.u[i] = Vec3(u[6i-5], u[6i-4], u[6i-3])
        model.θ[i] = Vec3(u[6i-2], u[6i-1], u[6i])
    end
    compute_forces!(model; update_state = true)
    model.reactions .= [sum(r[s]) for s in sets[1:length(model.constraints)]]
    return (u = model.u, θ = model.θ, reactions = [sum(r[s]) for s in sets])
end

"""
    critical_timestep(model; iters=60) -> Δt_crit

Critical time step of the central-difference scheme, `2 / ω_max`, with
`ω_max²` the largest eigenvalue of `M⁻¹ K` estimated by power iteration on the
elastic stiffness. Use a safety factor (e.g. 0.8) in practice.
"""
function critical_timestep(model::LDPMModel; iters = 60)
    K = assemble_stiffness(model.mesh, model.mat)
    M = assemble_mass(model.mesh, model.mat).diag
    x = rand(size(K, 1)); x ./= norm(x)
    λ = 0.0
    for _ in 1:iters
        y = (K * x) ./ M
        λ = dot(x, y)
        x = y ./ norm(y)
    end
    return 2 / sqrt(λ)
end
