# V57 findings

  Q      case  NR  NZ       dR       dZ  axial_face boundary  transfer_force  final_force relaxation_status  multiplier  energy_per_Q  translation_J_norm  translation_rayleigh  edge_J_fraction  translation_commutator  translation_chain  translation_identity_residual      min_rho  floor_fraction  transfer_to_equilibrium_distance
216      base 400 400 0.049624 0.100251   20.050125        N    4.224862e-11 2.717327e-17    TARGET_REACHED    0.941521      0.496162            0.007967          3.128205e-07         0.999976                0.007967           0.000039                   3.546933e-17 8.185662e-11             0.0                      4.767086e-10
216 dirichlet 400 400 0.049624 0.100251   20.050125        D    1.978571e-01 2.688524e-17    TARGET_REACHED    0.941511      0.496164            0.441196         -9.787945e-04         1.000000                0.441196           0.000039                   3.459700e-17 1.332802e-12             0.0                      3.744437e-03

- Discrete stationary branch, no continuum or global stability certificate.
- Even half-grid equilibrium excludes odd drift; odd spectrum is independently evaluated.
- Controlled modal probes are new perturbations, not the original v56 trajectory.
- Axial refinement holds radial grid fixed; optional radial2 is a separate control.
- Mixed precision: longdouble field/flux, float64 sparse solve and Ritz.
- Artificial Dirichlet face condition is a counterfactual, not a physical assertion.
- Only cases reaching the residual target enter the spectral and nonlinear probe stages.
- The 1e-18 positivity floor differs from the original 1e-15 floor to permit small extended tails; floor occupancy is recorded.
- Residual-based sign discrimination refers to the discrete symmetric odd operator, not the continuum; Ritz windows are local.
