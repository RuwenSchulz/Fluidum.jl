# Müller–Israel–Stewart versus Langevin description of charm-quark transport

Code for the paper by R. Schulz, F. Capellino and S. Masciocchi, "Müller–Israel–Stewart versus Langevin
description of charm-quark transport in an expanding quark–gluon plasma" (2026).

The charm quarks are probes on the QGP background. Their hydrodynamic equations are Fluidum's 5-field system
`matrix1d_visc_HQ_BG_consistent_m2!` (`src/Matrix/1d_viscous_HQ_cilindrical_BG_m2.jl`): fugacity, diffusion current
and the second moment, with the second moment not acting back on the current.

In the paper the bulk pressure of the charm also enters the out-of-equilibrium distribution function. `hq_m2_bulk.jl`
adds this. It is the same matrix with the bulk relaxation time τ_Π = (5/2) τ_π − (3/4) τ_n. The density, the current
and the shear rows are unchanged. Use it in place of `matrix1d_visc_HQ_BG_consistent_m2!`:

```julia
using Fluidum, StaticArrays
include("papers/mis_versus_langevin/hq_m2_bulk.jl")

# bg(τ, r) returns (T, u^r, ∂_τ T, ∂_r T, ∂_r u^r, ∂_τ u^r) of the background
matrix = matrix1d_visc_HQ_BG_m2_bulk!(background_fields = bg)
```

The results in the paper were computed with this file and the Fluidum code of this tag. The tag is upstream
Fluidum (fafafrens/Fluidum.jl, commit e1f2f56) with what the paper needs on top; `src/attractor/README.md` lists it.
