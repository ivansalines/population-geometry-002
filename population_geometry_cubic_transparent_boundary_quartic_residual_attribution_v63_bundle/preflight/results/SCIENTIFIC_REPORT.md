# V63 results

  Q case           branch    lambda_odd      res_odd        shift  cross_cubic  cross_error
216 base quadratic_actual -1.691641e-11 2.529468e-17 0.000000e+00 0.000000e+00 0.000000e+00
216 base     tangent_only -4.252180e-12 2.497143e-17 1.266423e-11 1.266423e-11 9.148851e-23
216 base       field_only -1.269755e-11 2.508959e-17 4.218860e-12 0.000000e+00 2.964965e-22
216 base     cubic_actual -3.330828e-14 2.493074e-17 1.688310e-11 1.266424e-11 2.053670e-22
216 base     cubic_charge -3.330945e-14 2.498590e-17 1.688310e-11 1.266451e-11 1.185712e-22

## Scaling
Empty DataFrame
Columns: [Q, branch, observable, n_resolved, exponent, log_prefactor, log_rms, same_sign]
Index: []

## Ratios
  Q case  tangent_shift  field_shift    ratio  ratio_resolved  nonadditivity  quartic_coefficient  quintic_coefficient  charge_shift  charge_shift_resolved
216 base   1.266423e-11 4.218860e-12 3.001813            True   1.202530e-17            -2.900414             -3.67487 -1.163146e-18                  False

## Independent shell scaling
  Q case           branch              observable  exponent
216 base     cubic_actual         quadratic_error  3.000856
216 base     cubic_actual             cubic_error  4.001055
216 base     cubic_actual quadratic_tangent_error  3.001141
216 base     cubic_actual     cubic_tangent_error  4.001304
216 base quadratic_actual         quadratic_error  3.000856
216 base quadratic_actual             cubic_error  4.001054
216 base quadratic_actual quadratic_tangent_error  3.001141
216 base quadratic_actual     cubic_tangent_error  4.001304

## Limitations
- Cubic Taylor approximation of discrete stable manifold, not exact nonlinear transparency. Finite exterior cut checked independently; all radial channels retained.
- Exterior charge branch iterates interior norm against the independent nonlinear exterior norm; field boundary still cubic and exterior finite. Odd static Schur-complement operator uses interior metric, not global dynamical spectrum. No even global tangent claimed.
- Tangent-only and field-only are deliberately inconsistent counterfactuals. Fixed multiplier in odd linearization by parity.
- Mixed precision; 10× Ritz residual is a numerical resolution indicator, not continuum or equilibrium error certificate. Near-zero signs are unresolved. Radial grid unchanged.
- Closer domains are cropped v58 seeds subsequently re-equilibrated, not historical v62 replay cases. Shell tangent scales both trace and direction.
