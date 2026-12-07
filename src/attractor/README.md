# src/attractor

What the code of the paper in `papers/mis_versus_langevin` needs on top of upstream Fluidum. Every function here
is a new name or a new method.

- `attractor.jl` holds the diagnostic switches (`HQ_TAUN_SCALE`, `FLUIDUM_HQ_MOMENTUM_DIMS`,
  `FLUIDUM_HQ_M2_MIXTURE`), the charm transport helpers (`hq_taun`, `hq_transport`, `hq_m2_mixture`),
  the `HQdiffusion` constructors, and the closure forms of the ideal charm matrices.
  It also accepts the earlier second-moment keys in the dict initializer.
- `profiles_cent1_cent2.jl` holds the `(cent1, cent2)` methods of `Profiles`.
- `detector_struct.jl` holds the detector table and the `InitialParameters` used here.

`HQdiffusion(slope, offset, mass)` freezes the linear law below T_fo = 0.156 GeV, as in the paper.
A bare `LinearDiffusion(slope, offset, mass)` freezes it at upstream's 0.180.

Outside this folder the branch adds the charm equations on a prescribed background
(`src/Matrix/1d_viscous_HQ_cilindrical_BG.jl` and `1d_viscous_HQ_cilindrical_BG_m2.jl`), their field layouts in
`src/fluidevo/initial_fields.jl`, the grand-canonical charm list and `charm_eos` in `src/EquationOfState/`,
and a wider `Integrals` compat in `Project.toml`.

## Upstream functions repaired on this branch

- `one_d_ideal_matrix_ruwen6`: column 3 of rows 1-2 was exchanged between A_t and A_r.
- `matrix1d_ideal_HQ_br_p_fugacity!`: `n`, `dn_dmu`, `dn_dT` were never bound, and the derivatives of n went into the P_h slots.
- `matrix1d_ideal_HQ_br_p_density!`: the same P_h slots, and α inverted with the fm⁻³ ↔ GeV³ factor off. Both now use
  `charm_pressure` and `charm_alpha`.
- `thermodynamic(T, α, list)` of a charm list: the Hessian was incomplete (∂²_T n and ∂²_α n were 0).
- `Profiles(x::TabulatedData; exp_tail = true)`: `exponential_tail_pointlike` needs `offset`; it is now a keyword, default 0.
- `hq_pressure`: used `x` and `ccbar`, which were not defined there. It is now the thermodynamics of `charm_quark_list`.
