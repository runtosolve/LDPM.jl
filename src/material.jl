# ---------------------------------------------------------------------------
# Mesoscale material parameters and vectorial constitutive law
# ---------------------------------------------------------------------------

"""
    LDPMMaterial(; ρ, E0, α, σt, σs, lt, σc0, Hc0, kwargs...)

LDPM mesoscale material parameters (Cusatis et al. 2011, Part I, Section 3).
Any consistent unit system may be used; the Chrono examples use N, mm, s
(so stresses in MPa and density in tonne/mm³).

Required
* `ρ`   — mass density
* `E0`  — effective normal modulus (facet normal stiffness)
* `σt`  — mesoscale tensile strength
* `lt`  — tensile characteristic length, `lt = 2 E0 Gt / σt²` (see
          [`characteristic_length`](@ref)); must exceed the longest lattice edge
* `σc0` — compressive (pore-collapse) yield stress

Optional (defaults in parentheses)
* `α`   — shear–normal coupling, `ET = α E0` (0.25)
* `σs`  — shear strength (`2.6 σt`, i.e. `rst = 2.6`)
* `nt`  — softening exponent (0.2)
* `Ed`  — densified normal modulus used once `-σN ≥ σc0` (`E0`)
* `β`   — volumetric–deviatoric coupling in the compressive boundary (0)
* `Hc0` — initial hardening modulus (`0.4 E0`)
* `Hc1` — final hardening modulus (0)
* `kc0` — transitional strain ratio, `εc1 = kc0 εc0` (2)
* `kc1`, `kc2` — deviatoric-to-volumetric damage parameters (1, 5)
* `kc3` — volumetric strain scale used in the deviatoric ratio (0.1)
* `μ0`, `μ∞` — initial and asymptotic friction coefficients (0.2, 0)
* `σN0` — transitional normal stress of the frictional law (600)
* `kt`  — tensile unloading parameter (0)
* `rs`  — shear softening modulus ratio (0)
* `elastic` — bypass all inelastic boundaries (false)
"""
Base.@kwdef struct LDPMMaterial
    ρ::Float64
    E0::Float64
    α::Float64 = 0.25
    σt::Float64
    σs::Float64 = 2.6 * σt
    nt::Float64 = 0.2
    lt::Float64
    Ed::Float64 = E0
    σc0::Float64
    β::Float64 = 0.0
    Hc0::Float64 = 0.4 * E0
    Hc1::Float64 = 0.0
    kc0::Float64 = 2.0
    kc1::Float64 = 1.0
    kc2::Float64 = 5.0
    kc3::Float64 = 0.1
    μ0::Float64 = 0.2
    μ∞::Float64 = 0.0
    σN0::Float64 = 600.0
    kt::Float64 = 0.0
    rs::Float64 = 0.0
    elastic::Bool = false
end

"Mesoscale fracture energy `Gt = lt σt² / (2 E0)`."
fracture_energy(m::LDPMMaterial) = m.lt * m.σt^2 / (2m.E0)

"Tensile characteristic length `lt = 2 E0 Gt / σt²`."
characteristic_length(E0, σt, Gt) = 2 * E0 * Gt / σt^2

"""
    macro_elastic_constants(m) -> (E, ν)

Macroscopic Young's modulus and Poisson's ratio predicted by LDPM-I Eq. (14):
`E = E0 (2 + 3α) / (4 + α)`, `ν = (1 − α) / (4 + α)`.
"""
macro_elastic_constants(m::LDPMMaterial) = macro_elastic_constants(m.E0, m.α)
macro_elastic_constants(E0, α) = (E0 * (2 + 3α) / (4 + α), (1 - α) / (4 + α))

"""
    FacetState

Internal variables of one facet: total strain `ε = (εN, εM, εL)`, stress
`σ = (σN, σM, σL)`, historical maxima of the normal and shear strains, the
effective strain and stress of the last step, accumulated internal work `Wint`,
crack opening `w`, and dissipated energy `DE`.
"""
struct FacetState
    ε::Vec3
    σ::Vec3
    εNmax::Float64
    εTmax::Float64
    εQ::Float64
    σQ::Float64
    Wint::Float64
    w::Float64
    DE::Float64
end
FacetState() = FacetState(zero(Vec3), zero(Vec3), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)

# -- tension / tension-shear fracturing boundary (LDPM-I Eqs. 16-21) --------
@inline function fracture_stress(m::LDPMMaterial, s::FacetState, εN, εT, εQ, εNmax, εTmax, ℓ)
    E0 = m.E0; α = m.α
    rst = m.σs / m.σt
    ω = atan(εN / (sqrt(α) * εT))            # εT = 0 -> π/2 (pure tension)
    sω = sin(ω); cω2 = cos(ω)^2
    σ0 = cω2 < 1e-15 ? m.σt :
         m.σt * (-sω + sqrt(sω^2 + 4α * cω2 / rst^2)) / (2α * cω2 / rst^2)
    ε0 = σ0 / E0
    Ht = m.lt > ℓ ? 2 * E0 / (m.lt / ℓ - 1) : 1e6 * E0   # lt ≤ ℓ: brittle limit
    Hs = m.rs * E0
    H0 = Hs / α + (Ht - Hs / α) * (2ω / π)^m.nt
    εmax = sqrt(εNmax^2 + α * εTmax^2)
    σbt = σ0 * exp(-H0 * max(εmax - ε0, 0.0) / σ0)
    if m.kt > 0
        εtr = m.kt * (εmax - σbt / E0)
        εtr > εQ && (σbt = 0.0)
    end
    σela = E0 * (εQ - s.εQ) + s.σQ
    return m.elastic ? σela : clamp(σela, 0.0, σbt)
end

# -- compressive boundary: pore collapse and compaction (LDPM-I Eqs. 22-25) --
# The deviatoric-to-volumetric ratio rDV = εD/εV is regularised with
# εv0 = kc3 εc0 (Chrono) so that it stays finite for εV → 0.
@inline function compression_stress(m::LDPMMaterial, s::FacetState, εN, εV)
    E0 = m.E0
    εD = εN - εV
    εDV = εV + m.β * εD
    εc0 = m.σc0 / E0
    εc1 = εc0 * m.kc0
    εv0 = εc0 * m.kc3
    rDV = εV <= 0 ? -abs(εD) / (εV - εv0) : abs(εD) / εv0
    Hc = (m.Hc0 - m.Hc1) / (1 + m.kc2 * max(rDV - m.kc1, 0.0)) + m.Hc1
    σc1 = m.σc0 + (εc1 - εc0) * Hc
    σbc = if -εDV <= 0
        m.σc0
    elseif -εDV <= εc1
        m.σc0 + max(-εDV - εc0, 0.0) * Hc
    else
        σc1 * exp((-εDV - εc1) * Hc / σc1)
    end
    ENc = -s.σ[1] < m.σc0 ? E0 : m.Ed
    σela = s.σ[1] + ENc * (εN - s.ε[1])
    return m.elastic ? σela : clamp(σela, -σbc, 0.0)
end

# -- frictional shear boundary (LDPM-I Eqs. 26-27) ---------------------------
@inline function shear_stress(m::LDPMMaterial, s::FacetState, εM, εL, σN)
    σbs = m.σs + (m.μ0 - m.μ∞) * m.σN0 - m.μ∞ * σN -
          (m.μ0 - m.μ∞) * m.σN0 * exp(σN / m.σN0)
    ET = m.α * m.E0
    σMe = s.σ[2] + (εM - s.ε[2]) * ET
    σLe = s.σ[3] + (εL - s.ε[3]) * ET
    σTe = hypot(σMe, σLe)
    σT = m.elastic ? σTe : clamp(σTe, 0.0, σbs)
    if σTe != 0
        return σT * σMe / σTe, σT * σLe / σTe
    else
        return 0.0, 0.0
    end
end

"""
    facet_update(m, s, ε, ℓ, εV, A) -> (σ::Vec3, s_new::FacetState)

Update the state of a facet with total strain `ε = (εN, εM, εL)`, edge length
`ℓ`, tetrahedron volumetric strain `εV` and projected area `A`. Returns the
facet traction vector in the local (n, m, l) frame and the new state.
Mirrors `ChMaterialVECT::ComputeStress` of Project Chrono.
"""
@inline function facet_update(m::LDPMMaterial, s::FacetState, ε::Vec3, ℓ::Float64, εV::Float64, A::Float64)
    E0 = m.E0; α = m.α
    εN, εM, εL = ε[1], ε[2], ε[3]
    εQ = sqrt(εN^2 + α * (εM^2 + εL^2))
    εT = sqrt(εM^2 + εL^2)
    εNmax = max(s.εNmax, εN)
    εTmax = max(s.εTmax, εT)
    if εQ == 0
        return zero(Vec3), FacetState(ε, zero(Vec3), εNmax, εTmax, 0.0, 0.0, s.Wint, s.w, s.DE)
    end
    local σ::Vec3
    if εN > 1e-15                      # fracturing (tension / tension-shear)
        σQ = fracture_stress(m, s, εN, εT, εQ, εNmax, εTmax, ℓ)
        σ = Vec3(σQ * εN / εQ, α * σQ * εM / εQ, α * σQ * εL / εQ)
    else                               # compression + friction
        σN = compression_stress(m, s, εN, εV)
        σM, σL = shear_stress(m, s, εM, εL, σN)
        σ = Vec3(σN, σM, σL)
    end
    dε = ε - s.ε
    σavg = (σ + s.σ) / 2
    Wint = s.Wint + ℓ * A * dot(σavg, dε)
    dεel = Vec3((σ[1] - s.σ[1]) / E0, (σ[2] - s.σ[2]) / (E0 * α), (σ[3] - s.σ[3]) / (E0 * α))
    DE = s.DE + ℓ * A * dot(σavg, dε - dεel)
    w = ℓ * norm(Vec3(εN - σ[1] / E0, εM - σ[2] / (E0 * α), εL - σ[3] / (E0 * α)))
    σQ = sqrt(σ[1]^2 + (σ[2]^2 + σ[3]^2) / α)
    return σ, FacetState(ε, σ, εNmax, εTmax, εQ, σQ, Wint, w, DE)
end
