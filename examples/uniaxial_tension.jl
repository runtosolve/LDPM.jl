# Direct tension of a 50 × 50 × 100 mm prism with fixed end platens.
# Run with:  julia --project=. -t auto examples/uniaxial_tension.jl
using LDPM, Random, Printf, StaticArrays

mat = LDPMMaterial(ρ = 2.338e-9, E0 = 60273.0, α = 0.25, σt = 3.44, σs = 8.944, nt = 0.4,
                   lt = 500.0, σc0 = 150.0, Hc0 = 24109.0, Hc1 = 6027.3, kc0 = 4.0, kc1 = 1.0,
                   kc2 = 5.0, kc3 = 0.1, μ0 = 0.4, μ∞ = 0.0, σN0 = 600.0)   # N, mm, s

rng = MersenneTwister(1)
box = Box(50.0, 50.0, 100.0)
mesh = generate_box_mesh(box, 6.0, 12.0; va = aggregate_volume_fraction(c = 375.0, w_c = 0.5), nF = 0.4, rng)
@printf("mesh: %d nodes, %d tets, %d facets\n", LDPM.nnodes(mesh), LDPM.ntets(mesh), LDPM.nfacets(mesh))

model = LDPMModel(mesh, mat)
bottom = nodes_where(mesh, x -> x[3] < 1e-9)
top = nodes_where(mesh, x -> x[3] > box.hi[3] - 1e-9)
fix!(model, bottom)
fix!(model, top, 1, 2)
v = 20.0                                   # mm/s, after a 0.2 ms ramp
ctop = prescribe!(model, top, 3, t -> v * min(t / 2e-4, 1.0))

dt = 0.8 * critical_timestep(model)
A = box.hi[1] * box.hi[2]
hist = NTuple{4,Float64}[]
run!(model, 3e-3; dt, every = 20,
     callback = m -> push!(hist, (m.t, v * max(m.t - 1e-4, 0) / box.hi[3], reaction(m, ctop) / A,
                                  kinetic_energy(m) / max(internal_work(m), eps()))))
σpk, i = findmax(h[3] for h in hist)
@printf("peak nominal stress %.3f MPa at strain %.2e (KE/Wint = %.1e); final %.3f MPa\n",
        σpk, hist[i][2], hist[i][4], hist[end][3])
open("tension_curve.csv", "w") do io
    println(io, "time,strain,stress,KE_over_Wint")
    for h in hist; @printf(io, "%.6e,%.6e,%.6e,%.3e\n", h...); end
end
write_vtk("tension", model)
