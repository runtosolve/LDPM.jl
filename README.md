# LDPM.jl

[![CI](https://github.com/runtosolve/LDPM.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/runtosolve/LDPM.jl/actions/workflows/CI.yml)

A Julia implementation of the Lattice Discrete Particle Model (LDPM) for simulating fracture, damage, and failure of concrete and other quasi-brittle materials under static, dynamic, and impact loading.

LDPM represents concrete at the coarse-aggregate scale. Spherical particles are placed randomly within the specimen volume according to the mix design and aggregate size distribution, a Delaunay tetrahedralization connects the particle centers, and a dual tessellation defines rigid polyhedral cells around each particle. Adjacent cells interact through planar facets governed by constitutive laws for tensile fracture, cohesive and frictional shear, and pore collapse under confined compression. Reinforcing bars can be embedded as beam elements coupled to the lattice.

## Status

Early development. The package currently loads and passes a placeholder test. Planned modules, in order:

1. Particle placement and size distribution from mix design (cement content, water-to-cement ratio, aggregate-to-cement ratio, Fuller curve parameters, minimum and maximum aggregate size).
2. Delaunay tetrahedralization and dual tessellation to generate cells and facets.
3. Facet constitutive laws (fracturing, shear, and compressive behavior) following Cusatis et al. (2011).
4. Explicit dynamic solver with contact for impact simulations.
5. Embedded reinforcement.
6. Calibration and validation examples against published compression, tension, and three-point bending tests.

## Installation

The package is not yet registered. Install directly from GitHub:

```julia
using Pkg
Pkg.add(url = "https://github.com/runtosolve/LDPM.jl")
```

## References

- Cusatis, G., Pelessone, D., and Mencarelli, A. (2011). Lattice Discrete Particle Model (LDPM) for failure behavior of concrete. I: Theory. *Cement and Concrete Composites*, 33(9), 881–890.
- Cusatis, G., Mencarelli, A., Pelessone, D., and Baylot, J. (2011). Lattice Discrete Particle Model (LDPM) for failure behavior of concrete. II: Calibration and validation. *Cement and Concrete Composites*, 33(9), 891–905.

## License

MIT. See [LICENSE](LICENSE).
