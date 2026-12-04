# Unconfined compression of a 50 × 50 × 100 mm prism, fixed (high-friction) platens.
# Run with:  julia --project=. -t auto examples/unconfined_compression.jl
using LDPM, Random, Printf, StaticArrays

mat = LDPMMaterial(ρ = 2.338e-9, E0 = 60273.0, α = 0.25, σt = 3.44, σs = 8.944, nt = 0.4,
                   lt = 500.0, σc0 = 150.0, Hc0 = 24109.0, Hc1 = 6027.3, kc0 = 4.0, kc1 = 1.0,
                   kc2 = 5.0, kc3 = 0.1, μ0 = 0.4, μ∞ = 0.0, σN0 = 600.0)

rng = MersenneTwister(2)
box = Box(50.0, 50.0, 100.0)
mesh = generate_box_mesh(box, 6.0, 12.0; va = aggregate_volume_fraction(c = 375.0, w_c = 0.5), nF = 0.4, rng)
@printf("mesh: %d nodes, %d tets, %d facets\n", LDPM.nnodes(mesh), LDPM.ntets(mesh), LDPM.nfacets(mesh))

model = LDPMModel(mesh, mat)
bottom = nodes_where(mesh, x -> x[3] < 1e-9)
top = nodes_where(mesh, x -> x[3] > box.hi[3] - 1e-9)
fix!(model, bottom)
fix!(model, top, 1, 2, 4, 5, 6)
v = -20.0
ctop = prescribe!(model, top, 3, t -> v * min(t / 5e-4, 1.0))

dt = 0.8 * critical_timestep(model)
A = box.hi[1] * box.hi[2]
hist = NTuple{4,Float64}[]
tend = 0.035                                 # strain ≈ 0.7 %
t0 = time()
run!(model, tend; dt, every = 50,
     callback = m -> push!(hist, (m.t, -v * max(m.t - 2.5e-4, 0) / box.hi[3], -reaction(m, ctop) / A,
                                  kinetic_energy(m) / max(internal_work(m), eps()))))
σpk, i = findmax(h[3] for h in hist)
@printf("%d steps in %.0f s; peak stress %.2f MPa at strain %.2e (KE/Wint = %.1e); final %.2f MPa\n",
        model.step, time() - t0, σpk, hist[i][2], hist[i][4], hist[end][3])
open("compression_curve.csv", "w") do io
    println(io, "time,strain,stress,KE_over_Wint")
    for h in hist; @printf(io, "%.6e,%.6e,%.6e,%.3e\n", h...); end
end
write_vtk("compression", model)
