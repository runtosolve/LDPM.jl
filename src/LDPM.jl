"""
    LDPM

A Julia implementation of the Lattice Discrete Particle Model (LDPM) for
simulating fracture, damage, and failure of concrete and other
quasi-brittle materials.

LDPM represents concrete as an assembly of rigid polyhedral cells built
around randomly placed coarse aggregate particles. Cells interact through
facets whose constitutive laws capture tensile fracture, cohesive and
frictional shear, and pore collapse under confined compression.

Reference: Cusatis, G., Pelessone, D., and Mencarelli, A. (2011).
"Lattice Discrete Particle Model (LDPM) for failure behavior of concrete.
I: Theory." Cement and Concrete Composites, 33(9), 881-890.
"""
module LDPM

export greet

"""
    greet()

Placeholder function confirming the package loads. Replaced as the
particle placement, tessellation, and constitutive modules are added.
"""
greet() = "LDPM.jl v$(pkgversion(LDPM))"

end # module LDPM
