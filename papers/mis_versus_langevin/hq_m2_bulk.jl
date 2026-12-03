# hq_m2_bulk.jl — the charm second moment with the bulk pressure in δf (2026-12-01).
#
# Fluidum's `one_d_HQ_BG_m2_matrix` closes the third moment S_Q with one coefficient cQ = I52/I42 for the whole
# off-equilibrium tensor δM = π_Q + Π_Q Δ. This is the same matrix with the bulk pressure carried by the scalar term of the
# freeze-out δf₂,
#     δf ⊃ a₂ f₀ Π_Q (Δ_μν k^μ k^ν − 3 I31/I10),   a₂ = 1/(5 I42 − 3 T I31) = 1/(2 I42)
# (no density, (1/3)∫dK Δ_μν k^μ k^ν δf = Π_Q), so that Π_Q enters S_Q with
#     cP = a₂ (5 I52 − 3 I31²/I10) = (5/2) cQ − (3/2) h ,   h = I31/(T I10) = M K3/K2 ,   cQ = M K4/K3 ,
# one charm species. The shear keeps cQ. What changes:
#   row Π_Q   τ_Π = D_s cP/2T and τ_Π (5/3 θ + D ln cP) Π_Q in place of τ_M (…); the (2/3) τ_M π·σ term and all sources stay
#   rows π_Q  −2 τ_Π Π_Q σ^{μν} in place of −2 τ_M Π_Q σ^{μν}
# Rows 1-2 (α, ν^r) do not see it (c_M = 0). The rows are affine in the fields, so the Π_Q part of every row is the difference
# of two evaluations of Fluidum's matrix at cP, and everything else is its value at cQ; Fluidum itself is untouched.
# Checked against covariant finite differences of the rows.

using Fluidum, StaticArrays

"(A_t, A_r, source) of the second-moment matrix with the bulk coefficient cP; arguments as Fluidum.one_d_HQ_BG_m2_matrix."
function m2_bulk_matrix(u, tau, rr, T, ur, dtT, drT, dtur, drur, n, dndT, dnda, h, dhdT, I31, dI31dT, dI31da,
        aQ, bQ, dbQdT, cQ, dcQdT, Ds)
    cP = 2.5 * cQ - 1.5 * h
    dcPdT = 2.5 * dcQdT - 1.5 * dhdT
    u0 = SVector(u[1], u[2], u[3], u[4], zero(u[5]))
    f(w, c, dc) = Fluidum.one_d_HQ_BG_m2_matrix(w, tau, rr, T, ur, dtT, drT, dtur, drur, n, dndT, dnda, h, dhdT,
        I31, dI31dT, dI31da, aQ, bQ, dbQdT, c, dc, Ds)
    At, Ax, s0 = f(u0, cQ, dcQdT)
    Bt, Bx, s1 = f(u, cP, dcPdT)
    _, _, s2 = f(u0, cP, dcPdT)
    return setindex(At, Bt[5, 5], 5, 5), setindex(Ax, Bx[5, 5], 5, 5), s0 + (s1 - s2)
end

"The evolution matrix: Fluidum.matrix1d_visc_HQ_BG_consistent_m2! with `m2_bulk_matrix` in place of Fluidum.one_d_HQ_BG_m2_matrix."
function matrix1d_visc_HQ_BG_m2_bulk!(; dmn_eps = 1e-6, background_fields, α_max = 200.0)
    (A_i, Source, ϕ, tau, X, params) -> matrix1d_visc_HQ_BG_m2_bulk!(A_i, Source, ϕ, tau, X, params;
        dmn_eps = dmn_eps, background_fields = background_fields, α_max = α_max)
end
function matrix1d_visc_HQ_BG_m2_bulk!(A_i, Source, ϕ, tau, X, params; dmn_eps = 1e-6, background_fields = nothing, α_max = 200.0)
    list = params.eos.hadron_list
    length(list.particle_list) == 1 || error("hq_m2_bulk.jl: one charm species only (cP is h_Π of a single mass)")
    T, ur, dtT, drT, drur, dtur = background_fields(tau, X[1])
    ch = Fluidum.charm_eos(T, clamp(ϕ[1], -α_max, α_max), list)
    Ds = Fluidum.DsT(params.diffusion, T) / T / Fluidum.fmGeV
    At, Ax, source = m2_bulk_matrix(ϕ, tau, X[1], T, ur, dtT, drT, dtur, drur, ch.n, ch.dndT, ch.dnda + dmn_eps, ch.h,
        ch.dhdT, ch.I31, ch.dI31dT, ch.dI31da, ch.aQ, ch.bQ, ch.dbQdT, ch.cQ, ch.dcQdT, Ds)
    Ainv = inv(At)
    Fluidum.A_mul_B!(A_i[1], Ainv, Ax)
    Fluidum.jgemvavx!(Source, Ainv, source)
end
