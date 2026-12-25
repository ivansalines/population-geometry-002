# V62 results

   Q case           branch    lambda_odd      res_odd        shift  cross_nonlinear_tangent  cross_error
 216 base    linear_actual -2.051540e-08 2.506835e-17 0.000000e+00             0.000000e+00 0.000000e+00
 216 base     tangent_only -6.849868e-09 2.518877e-17 1.366553e-08             1.366553e-08 1.074664e-22
 216 base       field_only -1.369309e-08 2.509693e-17 6.822310e-09             0.000000e+00 3.646978e-22
 216 base  quadratic_fixed -1.704792e-11 2.517804e-17 2.049835e-08             1.367599e-08 3.627114e-22
 216 base quadratic_actual -1.691641e-11 2.498164e-17 2.049848e-08             1.367599e-08 6.297437e-23
1269 base    linear_actual -8.488862e-13 2.765169e-17 0.000000e+00             0.000000e+00 0.000000e+00
1269 base     tangent_only -2.830740e-13 2.702744e-17 5.658122e-13             5.658122e-13 2.202557e-22
1269 base       field_only -5.658338e-13 2.730723e-17 2.830523e-13             0.000000e+00 2.500836e-22
1269 base  quadratic_fixed -9.925317e-18 2.680993e-17 8.488762e-13             5.658239e-13 2.920195e-22
1269 base quadratic_actual -9.890688e-18 2.739718e-17 8.488763e-13             5.658239e-13 1.438427e-21

## Scaling
Empty DataFrame
Columns: [Q, branch, observable, n_resolved, exponent, log_prefactor, log_rms, sign_constant]
Index: []

## Independent shell scaling
   Q case           branch    observable  exponent
 216 base    linear_actual   ghost_error  3.000857
 216 base    linear_actual tangent_error  3.001142
 216 base quadratic_actual   ghost_error  3.000857
 216 base quadratic_actual tangent_error  3.001142
1269 base    linear_actual   ghost_error  3.000019
1269 base    linear_actual tangent_error  3.000026
1269 base quadratic_actual   ghost_error  3.000019
1269 base quadratic_actual tangent_error  3.000026

## Limitations
- Quadratic Taylor approximation to discrete stable manifold, not exact nonlinear transparency. Radial grid fixed.
- Interior-only fixed charge as in v61; exterior shell charge is measured, not incorporated in the constraint. Shell solves fixed trace and fixed multiplier, not full coupled exterior equilibrium.
- Tangent-only and field-only are deliberately inconsistent counterfactuals, not physical spectra. Matching multiplier held fixed when differentiating odd sector (parity).
- Ritz residual threshold 10 times residual is an indicator, not equilibrium or continuum certificate. Mixed precision; near-zero signs may be unresolved.
- Shell far linear closure tested at two lengths; finite shell and float64 accuracy limit high-order error fits. No radial refinement.
