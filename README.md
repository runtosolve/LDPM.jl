# LDPM.jl

[![CI](https://github.com/runtosolve/LDPM.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/runtosolve/LDPM.jl/actions/workflows/CI.yml)

A Julia implementation of the Lattice Discrete Particle Model (LDPM) for simulating fracture, damage, and failure of concrete and other quasi-brittle materials under static, dynamic, and impact loading.

LDPM represents concrete at the coarse-aggregate scale. Spherical particles are placed randomly within the specimen volume according to the mix design and aggregate size distribution, a Delaunay tetrahedralization connects the particle centers, and a dual tessellation defines rigid polyhedral cells around each particle. Adjacent cells interact through planar facets governed by vectorial constitutive laws for tensile fracture, cohesive and frictional shear, and pore collapse under confined compression.

## What is implemented

| Module | Source file | Notes |
|---|---|---|
| Fuller-curve particle size list, mix-design volume fraction | `src/geometry.jl` | LDPM-I Section 2.1; same sampling as the NU-FreeCAD preprocessor |
| Surface nodes and random sequential particle placement in a prism | `src/geometry.jl` | grid-accelerated overlap checks |
| Delaunay tetrahedralization | `src/geometry.jl` | Qhull via [MiniQhull.jl](https://github.com/gridap/MiniQhull.jl) |
| Facet tessellation (edge, face and tet points; 12 projected facets per tetrahedron) | `src/geometry.jl` | identical to the Chrono Workbench output to 1e-11 (see tests) |
| Polyhedral cell volumes and rotational inertia | `src/geometry.jl` | exact sub-tetrahedron integration, lumped |
| Vectorial constitutive law: tension/tension-shear softening, pore collapse and compaction, frictional shear | `src/material.jl` | LDPM-I Section 3, ported from Project Chrono `ChMaterialVECT` |
| Rigid-cell facet kinematics, nodal force and moment assembly | `src/model.jl` | LDPM-I Eqs. 2-4, multithreaded |
| Explicit central-difference solver with prescribed velocities, reactions, energies | `src/explicit.jl` | lumped mass |
| Sparse elastic stiffness, static solution, critical time step | `src/stiffness.jl` | power iteration on `M⁻¹K` |
| Chrono Workbench `*-data-*.dat` import, legacy VTK export | `src/io.jl` | run NU-FreeCAD / Chrono meshes directly |

Not yet implemented: contact with external bodies, embedded reinforcement, implicit solvers, large rotations.

## Installation

The package is not yet registered. Install directly from GitHub:

```julia
using Pkg
Pkg.add(url = "https://github.com/runtosolve/LDPM.jl")
```

## Quick start

Unconfined compression of a 50 × 50 × 100 mm prism (units N, mm, s; stresses in MPa, density in t/mm³):

```julia
using LDPM, Random

mat = LDPMMaterial(ρ = 2.338e-9, E0 = 60273.0, α = 0.25, σt = 3.44, σs = 8.944, nt = 0.4,
                   lt = 500.0, σc0 = 150.0, Hc0 = 24109.0, Hc1 = 6027.3, kc0 = 4.0,
                   μ0 = 0.4, σN0 = 600.0)

box  = Box(50.0, 50.0, 100.0)
mesh = generate_box_mesh(box, 6.0, 12.0;                    # d0 = 6 mm, da = 12 mm
                         va = aggregate_volume_fraction(c = 375.0, w_c = 0.5),
                         nF = 0.4, rng = MersenneTwister(1))

model  = LDPMModel(mesh, mat)
bottom = nodes_where(mesh, x -> x[3] < 1e-9)
top    = nodes_where(mesh, x -> x[3] > 100 - 1e-9)
fix!(model, bottom)                                         # all six dofs
fix!(model, top, 1, 2, 4, 5, 6)
ctop = prescribe!(model, top, 3, t -> -20.0 * min(t / 5e-4, 1.0))   # mm/s

curve = Tuple{Float64,Float64}[]
run!(model, 0.035; dt = 0.8 * critical_timestep(model), every = 50,
     callback = m -> push!(curve, (20.0 * max(m.t - 2.5e-4, 0) / 100, -reaction(m, ctop) / 2500)))
write_vtk("compression", model)                             # ParaView: *_particles.vtk, *_facets.vtk
```

`examples/` contains this script, a direct-tension version, and a runner for the unconfined-compression benchmark of Lale et al. (2026) on the mesh distributed with the Chrono LDPM template projects. Run the examples with `julia --project=. -t auto examples/<name>.jl`; facet evaluation is multithreaded.

### Material parameters

`LDPMMaterial` follows the notation of Cusatis et al. (2011) and the Chrono implementation: `E0`, `α` (elastic), `σt`, `σs`, `lt` (or `Gt` through `characteristic_length`), `nt` (fracture), `σc0`, `Hc0`, `Hc1`, `kc0`, `kc1`, `kc2`, `kc3`, `Ed`, `β` (compression), `μ0`, `μ∞`, `σN0` (friction). The parameter set above is the benchmark concrete of Lale et al. (2026), which is the Section 8 column of Table 2 in LDPM-II. The particle-placement rules (surface mesh size `1.5 d0`, surface-node spacing `1.1 d0`, particle gap `0.2 d0`) follow LDPM-I Section 2. The macroscopic elastic constants are approximately `E = E0 (2 + 3α)/(4 + α)` and `ν = (1 − α)/(4 + α)` (`macro_elastic_constants`).

## Verification

`test/runtests.jl` checks, among other things:

- the 12 facets of a regular tetrahedron (centroids, projected areas, normals, sub-volumes) against the reference file written by the Chrono Workbench preprocessor (`test/data/chrono_single_tet`);
- cell volumes sum to the specimen volume; rigid-body motion gives zero facet strain; a uniform strain field projects correctly on every facet;
- single-facet response: tensile peak equals `σt`, the work to failure equals `Gt = lt σt²/(2 E0)`, pure shear peaks at `σs`, compression yields at `σc0` and hardens;
- static elastic solution: macroscopic `E` and `ν` within a few percent of the LDPM-I closed form on a 479-node prism;
- explicit dynamics: the central-difference staggered energy is conserved in elastic free vibration; direct tension peaks near `σt` and softens with negligible kinetic energy.

### Benchmark: unconfined compression (Lale et al. 2026, "fixed" platens)

Running `examples/chrono_benchmark_uc.jl` on the 100 × 100 × 200 mm prism of the Chrono template project (2533 nodes, 12637 tetrahedra, 151644 facets) with the benchmark parameters reproduces the stress-strain response reported in Figure 6 of the paper (peak of about 60 MPa at a strain of about 0.003, followed by gradual softening):

| Nominal strain | Nominal stress (MPa) | KE / Wint |
|---|---|---|
| 0.0010 | 34.4 | 5.9e-07 |
| 0.0020 | 54.8 | 2.2e-07 |
| 0.0030 | 60.3 | 1.4e-07 |
| 0.0033 (peak) | 60.4 | 1.4e-07 |
| 0.0040 | 59.6 | 7.1e-05 |
| 0.0050 | 58.4 | 1.1e-04 |

165,106 explicit steps (Δt = 0.9 Δt_crit = 1.21 µs) took 457 s on 10 threads of an Apple M3 Max. The reference curves in the paper peak at about 60 MPa near a strain of 0.003 and decrease to about 48 MPa at a strain of 0.01.

## References

- Cusatis, G., Pelessone, D., and Mencarelli, A. (2011). Lattice Discrete Particle Model (LDPM) for failure behavior of concrete. I: Theory. *Cement and Concrete Composites*, 33(9), 881–890. https://doi.org/10.1016/j.cemconcomp.2011.02.011
- Cusatis, G., Mencarelli, A., Pelessone, D., and Baylot, J. (2011). Lattice Discrete Particle Model (LDPM) for failure behavior of concrete. II: Calibration and validation. *Cement and Concrete Composites*, 33(9), 891–905. https://doi.org/10.1016/j.cemconcomp.2011.02.010
- Lale, E., Eliáš, J., Yu, K., Troemner, M., et al. (2026). Lattice Discrete Particle Model (LDPM): Comparison of various time integration solvers and implementations. arXiv:2603.13190. https://arxiv.org/abs/2603.13190
- Project Chrono LDPM module (`chrono_ldpm`, E. Lale and K. Yu): https://github.com/Concrete-Chrono-Development/chrono-concrete
- NU-FreeCAD / Chrono Workbench preprocessor (M. Troemner): https://github.com/Concrete-Chrono-Development/chrono-preprocessor

## License

MIT. See [LICENSE](LICENSE). The single-tetrahedron reference data in `test/data` was generated with the BSD-licensed Chrono Workbench.
