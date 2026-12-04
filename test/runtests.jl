using LDPM
using Test
using LinearAlgebra, StaticArrays, Random, Statistics

const Vec3 = LDPM.Vec3

# Benchmark concrete of Lale et al. (2026) / Chrono template projects (N, mm, s)
const MAT = LDPMMaterial(ρ = 2.338e-9, E0 = 60273.0, α = 0.25, σt = 3.44, σs = 8.944, nt = 0.4,
                         lt = 500.0, σc0 = 150.0, Hc0 = 24109.0, Hc1 = 6027.3, kc0 = 4.0,
                         kc1 = 1.0, kc2 = 5.0, kc3 = 0.1, μ0 = 0.4, μ∞ = 0.0, σN0 = 600.0)

@testset "LDPM.jl" begin

@testset "material helpers" begin
    @test fracture_energy(MAT) ≈ MAT.lt * MAT.σt^2 / (2MAT.E0)
    @test characteristic_length(MAT.E0, MAT.σt, fracture_energy(MAT)) ≈ MAT.lt
    E, ν = macro_elastic_constants(MAT)
    @test E ≈ MAT.E0 * (2 + 3 * 0.25) / (4 + 0.25)
    @test ν ≈ 0.75 / 4.25
    m = LDPMMaterial(ρ = 1.0, E0 = 100.0, σt = 1.0, lt = 10.0, σc0 = 5.0)
    @test m.σs == 2.6 && m.Ed == 100.0 && m.Hc0 == 40.0
end

@testset "facet constitutive law" begin
    ℓ = 10.0; A = 1.0
    # pure tension: peak = σt, dissipated work = Gt
    s = FacetState(); σN = Float64[]; εs = collect(range(0, 0.02, length = 20001))
    for ε in εs
        σ, s = facet_update(MAT, s, Vec3(ε, 0, 0), ℓ, 0.0, A)
        push!(σN, σ[1])
    end
    @test maximum(σN) ≈ MAT.σt rtol = 1e-3
    W = ℓ * sum(0.5 * (σN[i] + σN[i+1]) * (εs[i+1] - εs[i]) for i in 1:length(εs)-1)
    @test W ≈ fracture_energy(MAT) rtol = 1e-4
    @test s.Wint ≈ W rtol = 1e-6
    @test s.DE < s.Wint && s.DE > 0.9 * s.Wint       # almost all work dissipated
    @test s.w ≈ ℓ * 0.02 rtol = 1e-3                  # crack opening at zero stress
    # tension-shear: shear peak = σs in pure shear; mixed mode stays inside the envelope
    function peaks(εN, εT)
        s = FacetState(); pN = 0.0; pT = 0.0
        for λ in range(0, 0.01, length = 4001)
            σ, s = facet_update(MAT, s, Vec3(λ * εN, λ * εT, 0), ℓ, 0.0, A)
            pN = max(pN, σ[1]); pT = max(pT, hypot(σ[2], σ[3]))
        end
        pN, pT
    end
    @test peaks(1e-12, 1.0)[2] ≈ MAT.σs rtol = 1e-3       # pure shear in the fracturing branch
    pN, pT = peaks(1.0, 1.0)
    @test 0 < pN < MAT.σt && 0 < pT < MAT.σs
    # pure shear under zero normal strain hits the frictional boundary σs
    s = FacetState(); σT = 0.0
    for ε in range(0, 0.01, length = 2001)
        σ, s = facet_update(MAT, s, Vec3(0, ε, 0), ℓ, 0.0, A); σT = max(σT, σ[2])
    end
    @test σT ≈ MAT.σs rtol = 1e-6
    # friction: shear strength grows with compression
    s = FacetState(); σTc = 0.0
    for ε in range(0, 0.01, length = 2001)
        σ, s = facet_update(MAT, s, Vec3(-2e-3, ε, 0), ℓ, -2e-3 / 3, A); σTc = max(σTc, σ[2])
    end
    @test σTc > MAT.σs
    # compression (uniaxial strain, εV = εN/3): elastic to σc0, then hardening
    s = FacetState(); σc = Float64[]; εc = collect(range(0, -0.05, length = 5001))
    for ε in εc
        σ, s = facet_update(MAT, s, Vec3(ε, 0, 0), ℓ, ε / 3, A); push!(σc, σ[1])
    end
    i0 = findfirst(<=(-0.5 * MAT.σc0 / MAT.E0), εc)
    @test σc[i0] ≈ MAT.E0 * εc[i0] rtol = 1e-6
    @test minimum(σc) < -MAT.σc0
    @test σc[end] < σc[findfirst(<=(-0.01), εc)] < -MAT.σc0   # monotonic hardening
    # elastic flag bypasses all boundaries
    me = LDPMMaterial(ρ = MAT.ρ, E0 = MAT.E0, α = MAT.α, σt = MAT.σt, lt = MAT.lt, σc0 = MAT.σc0, elastic = true)
    σ, _ = facet_update(me, FacetState(), Vec3(1e-3, 1e-3, -1e-3), ℓ, 0.0, A)
    @test σ ≈ Vec3(MAT.E0 * 1e-3, MAT.α * MAT.E0 * 1e-3, -MAT.α * MAT.E0 * 1e-3)
end

@testset "tessellation vs Chrono Workbench single tetrahedron" begin
    dir = joinpath(@__DIR__, "data", "chrono_single_tet")
    ref = read_chrono_mesh(dir, "LDPM_debugRegTet")
    @test LDPM.nnodes(ref) == 4 && LDPM.ntets(ref) == 1 && LDPM.nfacets(ref) == 12
    mesh = tessellate(ref.X, fill(0.6, 4), ref.tets)
    @test mesh.fi == ref.fi && mesh.fj == ref.fj
    @test maximum(norm.(mesh.center .- ref.center)) < 1e-9
    @test maximum(abs.(mesh.area .- ref.area)) < 1e-9
    @test maximum(norm.(mesh.n .- ref.n)) < 1e-9
    Vt = LDPM.tet_volume(ref.X...)
    @test sum(mesh.Vcell) ≈ Vt
    @test sum(ref.Vcell) ≈ Vt rtol = 1e-8
    @test all(mesh.Vcell .≈ Vt / 4)                      # regular tet: equal cells
    rows = LDPM._read_rows(joinpath(dir, "LDPM_debugRegTet-data-facets.dat"))
    subvol = [abs(LDPM.tet_volume(mesh.X[mesh.fi[k]], mesh.verts[k]...)) +
              abs(LDPM.tet_volume(mesh.X[mesh.fj[k]], mesh.verts[k]...)) for k in 1:12]
    @test maximum(abs.(subvol .- [r[5] for r in rows])) < 1e-9
    for k in 1:12                                        # orthonormal local frames
        @test abs(dot(mesh.n[k], mesh.m[k])) < 1e-12
        @test abs(dot(mesh.n[k], mesh.l[k])) < 1e-12
        @test norm(mesh.l[k]) ≈ 1
    end
end

@testset "particle generation" begin
    rng = MersenneTwister(0)
    V = 1e6
    ds = particle_diameters(V, 4.0, 16.0; va = 0.7, nF = 0.5, rng)
    @test issorted(ds, rev = true)
    @test all(4.0 .<= ds .<= 16.0)
    @test sum(π / 6 * d^3 for d in ds) ≈ V * 0.7 * (1 - 0.5) rtol = 5e-3
    @test aggregate_volume_fraction(c = 375.0, w_c = 0.5) ≈ 1 - 375 / 3150 - 187.5 / 1000
    box = Box(40.0, 40.0, 40.0)
    surf = box_surface_nodes(box, 8.0; rng)
    @test length(surf) == 8 + 12 * 4 + 6 * 16
    X, d = place_particles(box, [10.0, 8.0, 6.0], surf, 4.0; rng)
    @test length(X) == length(surf) + 3 && d[end] == 6.0 && d[1] == 4.4
    for i in length(surf)+1:length(X), j in 1:i-1
        @test norm(X[i] - X[j]) >= (d[i] + d[j]) / 2 + 0.8 - 1e-12
    end
end

rng = MersenneTwister(1)
box = Box(50.0, 50.0, 100.0)
mesh = generate_box_mesh(box, 6.0, 12.0; va = 0.69, nF = 0.4, rng)
bottom = nodes_where(mesh, x -> x[3] < 1e-9)
top = nodes_where(mesh, x -> x[3] > 100 - 1e-9)

@testset "box mesh" begin
    @test sum(mesh.Vcell) ≈ LDPM.volume(box) rtol = 1e-10
    @test LDPM.nfacets(mesh) == 12LDPM.ntets(mesh)
    @test all(mesh.area .> 0) && all(mesh.ℓ .> 0)
    @test all(i -> all(mesh.Icell[i] .> 0), 1:LDPM.nnodes(mesh))
    @test length(bottom) > 20 && length(top) > 20
    @test count(mesh.surface) == length(box_surface_nodes(box, 9.0; rng))
    # facet strains vanish for rigid-body motion
    model = LDPMModel(mesh, MAT)
    θ = Vec3(1e-3, -2e-3, 3e-3); u0 = Vec3(0.1, 0.2, -0.3)
    for i in 1:LDPM.nnodes(mesh)
        model.u[i] = u0 + cross(θ, mesh.X[i]); model.θ[i] = θ
    end
    @test maximum(norm(LDPM.facet_strain(model, k)) for k in 1:LDPM.nfacets(mesh)) < 1e-12
    # uniform strain field reproduces the projected strain tensor on every facet
    ε = 1e-3
    for i in 1:LDPM.nnodes(mesh)
        model.u[i] = Vec3(ε * mesh.X[i][1], 0, 0); model.θ[i] = zero(Vec3)
    end
    for k in 1:200:LDPM.nfacets(mesh)
        e = LDPM.facet_strain(model, k)
        n = mesh.n[k]
        @test e[1] ≈ ε * n[1]^2 atol = 1e-12
        @test e[2] ≈ ε * n[1] * mesh.m[k][1] atol = 1e-12
    end
end

@testset "static elastic solution" begin
    model = LDPMModel(mesh, MAT)
    fix!(model, bottom, 3)
    fix!(model, nodes_where(mesh, x -> x[3] < 1e-9 && x[1] < 1e-9 && x[2] < 1e-9), 1, 2)
    fix!(model, nodes_where(mesh, x -> x[3] < 1e-9 && x[1] > 50 - 1e-9 && x[2] < 1e-9), 2)
    δ = 0.01
    res = static_solve!(model; prescribed = [(top, 3, δ)])
    E = res.reactions[end] / 2500 / (δ / 100)
    Eth, νth = macro_elastic_constants(MAT)
    @test isapprox(E, Eth; rtol = 0.08)
    left = nodes_where(mesh, x -> x[1] < 1e-9); right = nodes_where(mesh, x -> x[1] > 50 - 1e-9)
    ν = -(mean(model.u[i][1] for i in right) - mean(model.u[i][1] for i in left)) / 50 / (δ / 100)
    @test isapprox(ν, νth; atol = 0.03)
    @test res.reactions[1] ≈ -res.reactions[end] rtol = 1e-8        # equilibrium
    @test mean(model.u[i][3] for i in top) ≈ δ
    K = assemble_stiffness(mesh, MAT)
    @test norm(K - K', Inf) < 1e-9 * norm(K, Inf)
    M = assemble_mass(mesh, MAT)
    @test sum(M.diag[1:6:end]) ≈ MAT.ρ * LDPM.volume(box)
    @test all(s.Wint >= 0 for s in model.state)
end

@testset "explicit dynamics" begin
    # 1. elastic free vibration conserves energy after the load pulse
    me = LDPMMaterial(ρ = MAT.ρ, E0 = MAT.E0, α = MAT.α, σt = MAT.σt, lt = MAT.lt, σc0 = MAT.σc0, elastic = true)
    model = LDPMModel(mesh, me)
    fix!(model, bottom)
    dtc = critical_timestep(model)
    @test 1e-7 < dtc < 1e-5
    corner = nodes_where(mesh, x -> x[3] > 100 - 1e-9 && x[1] < 1e-9 && x[2] < 1e-9)
    tp = 2e-4
    pulse(m, t) = (m.fext[corner[1]] = Vec3(t < tp ? 50.0 * t / tp : 0.0, 0, 0))
    Wext = Ref(0.0)
    vprev = copy(model.v); ωprev = copy(model.ω)
    H = Float64[]           # staggered energy ½ v₋·M·v₊ + U(uₙ), conserved by central differences
    function cb(m)
        if m.t <= tp + 2dtc
            Wext[] += dot(m.fext[corner[1]], m.v[corner[1]]) * 0.8dtc
        end
        ke = 0.5 * sum(m.mass[i] * dot(vprev[i], m.v[i]) + dot(m.inertia[i] .* ωprev[i], m.ω[i]) for i in eachindex(m.v))
        push!(H, ke + internal_work(m))
        copyto!(vprev, m.v); copyto!(ωprev, m.ω)
    end
    run!(model, 2e-3; dt = 0.8dtc, pre = pulse, callback = cb)
    @test model.step == ceil(Int, 2e-3 / (0.8dtc) - 1e-9)
    Hpost = H[end-1000:end]
    @test maximum(Hpost) - minimum(Hpost) < 0.01 * maximum(H)
    @test isapprox(H[end], Wext[]; rtol = 0.1)
    @test dissipated_energy(model) < 1e-6 * internal_work(model)
    # 2. uniaxial tension to failure: peak near σt, softening, quasi-static
    model = LDPMModel(mesh, MAT)
    fix!(model, bottom)
    fix!(model, top, 1, 2)
    ctop = prescribe!(model, top, 3, t -> 20.0 * min(t / 2e-4, 1.0))
    hist = NTuple{4,Float64}[]
    run!(model, 2.5e-3; dt = 0.8dtc, every = 10,
         callback = m -> push!(hist, (m.t, reaction(m, ctop) / 2500, kinetic_energy(m), internal_work(m))))
    σpk, ipk = findmax(h[2] for h in hist)
    @test 0.8MAT.σt < σpk < 1.3MAT.σt
    @test hist[end][2] < 0.7σpk
    @test hist[ipk][3] / hist[ipk][4] < 1e-2
    @test dissipated_energy(model) > 0
    @test maximum(s.w for s in model.state) > 0.01
    # VTK output
    mktempdir() do dir
        write_vtk(joinpath(dir, "out"), model)
        @test isfile(joinpath(dir, "out_particles.vtk")) && isfile(joinpath(dir, "out_facets.vtk"))
        @test filesize(joinpath(dir, "out_facets.vtk")) > 1000
    end
end

end
