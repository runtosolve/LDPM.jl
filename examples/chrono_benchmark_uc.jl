# Unconfined compression benchmark of Lale et al. (2026), "fixed" platen case,
# on the LDPM geometry shipped with the Chrono LDPM template projects
# (100 × 100 × 200 mm prism, 2533 nodes, 12637 tetrahedra).
#
#   git clone --depth 1 --filter=blob:none --sparse https://github.com/Concrete-Chrono-Development/chrono-concrete
#   cd chrono-concrete && git sparse-checkout set template_project_ldpm
#   julia --project=. -t auto examples/chrono_benchmark_uc.jl "chrono-concrete/template_project_ldpm/Unconfined Compression/LDPMgeo000Box000" [tend]
using LDPM, Printf, StaticArrays

dir = length(ARGS) >= 1 ? ARGS[1] : error("pass the LDPMgeo000Box000 directory")
tend = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 0.2

mat = LDPMMaterial(ρ = 2.338e-9, E0 = 60273.0, α = 0.25, σt = 3.44, σs = 8.944, nt = 0.4,
                   lt = 500.0, σc0 = 150.0, Hc0 = 24109.0, Hc1 = 6027.3, kc0 = 4.0, kc1 = 1.0,
                   kc2 = 5.0, kc3 = 0.1, μ0 = 0.4, μ∞ = 0.0, σN0 = 600.0)

mesh = read_chrono_mesh(dir, "LDPMgeo000")
lo = minimum(x -> x[3], mesh.X); hi = maximum(x -> x[3], mesh.X)
xs = extrema(x -> x[1], mesh.X); ys = extrema(x -> x[2], mesh.X)
A = (xs[2] - xs[1]) * (ys[2] - ys[1]); H = hi - lo
@printf("mesh: %d nodes, %d tets, %d facets; %.0f x %.0f x %.0f mm\n", LDPM.nnodes(mesh),
        LDPM.ntets(mesh), LDPM.nfacets(mesh), xs[2] - xs[1], ys[2] - ys[1], H)

model = LDPMModel(mesh, mat)
bottom = nodes_where(mesh, x -> x[3] < lo + 1e-6)
top = nodes_where(mesh, x -> x[3] > hi - 1e-6)
fix!(model, bottom)
fix!(model, top, 1, 2, 4, 5, 6)
v = -5.0                                                  # mm/s after a 2 ms ramp
ctop = prescribe!(model, top, 3, t -> v * min(t / 2e-3, 1.0))

dt = 0.9 * critical_timestep(model)
@printf("critical time step %.3e s, using %.3e s, %d threads\n", dt / 0.9, dt, Threads.nthreads())
hist = NTuple{4,Float64}[]
t0 = time()
run!(model, tend; dt, every = 200,
     callback = m -> push!(hist, (m.t, -v * max(m.t - 1e-3, 0) / H, -reaction(m, ctop) / A,
                                  kinetic_energy(m) / max(internal_work(m), eps()))))
σpk, i = findmax(h[3] for h in hist)
@printf("%d steps in %.0f s; peak stress %.2f MPa at strain %.2e; final %.2f MPa\n",
        model.step, time() - t0, σpk, hist[i][2], hist[end][3])
open("chrono_uc_fixed.csv", "w") do io
    println(io, "time,strain,stress,KE_over_Wint")
    for h in hist; @printf(io, "%.6e,%.6e,%.6e,%.3e\n", h...); end
end
write_vtk("chrono_uc_fixed", model)
