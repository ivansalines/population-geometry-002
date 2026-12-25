# V66 all-order exterior convergence audit

   Q case         L       dz  multiplier                                                     source  potential_gap_min  trace_physical_max  majorant_ball  majorant_radius_lower  majorant_contraction  unit_trace_inside_bound  coefficient_scale  shell_length  long_shell_length
1269 base 20.050125 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated           0.284779            0.000096       0.128463             692.945804              0.989122                     True         346.472902          40.0          50.025063

## Finite-order radius estimates (not certificates)
   Q case         L       dz  multiplier                                                     source          observable  window  radius_estimate  ratio_intercept      fit_rms  last_ratio_radius
1269 base 20.050125 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated          field_face       4      7329.373008         0.000136 5.308981e-10        7851.501629
1269 base 20.050125 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated          field_face       8      7325.978404         0.000137 3.486647e-09        7851.501629
1269 base 20.050125 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated          field_face      12      7321.114162         0.000137 1.158114e-08        7851.501629
1269 base 20.050125 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated        tangent_face       4      7319.887464         0.000137 9.209054e-10        7524.341353
1269 base 20.050125 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated        tangent_face       8      7313.821459         0.000137 6.317994e-09        7524.341353
1269 base 20.050125 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated        tangent_face      12      7304.274809         0.000137 2.319620e-08        7524.341353
1269 base 20.050125 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated         field_shell       4      7338.538068         0.000136 2.713042e-10        7840.820173
1269 base 20.050125 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated         field_shell       8      7336.635226         0.000136 2.009200e-09        7840.820173
1269 base 20.050125 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated         field_shell      12      7333.107757         0.000136 8.769555e-09        7840.820173
1269 base 20.050125 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated absolute_projection       4      7328.551740         0.000136 5.684851e-10        7852.141685
1269 base 20.050125 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated absolute_projection       8      7324.887495         0.000137 3.775383e-09        7852.141685
1269 base 20.050125 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated absolute_projection      12      7319.495410         0.000137 1.290361e-08        7852.141685

## Limitations
- The analytic majorant applies to the exact discrete exterior operator at fixed multiplier and fixed radial grid, with matched linear far closure or the decaying infinite exterior. Floating-point inputs and computed values are not interval certified. It gives a sufficient lower bound, not an actual radius.
- Norm ratios, root indicators and Domb-Sykes intercepts are finite-order diagnostics, not upper/lower bounds. Norm projections may mask cancellations. Failed direct Picard solves are not singularities.
- Direct nonlinear and tangent solves use a finite exterior with matched linear far closure; two lengths quantify truncation sensitivity. The error indicator is not a rigorous forward bound. No claim of infinite-order numerical evaluation, global equilibrium transparency or continuum neutral eigenvalue.
- By default traces are cropped v58 seeds, not re-equilibrated v65 fields. Optional replay reconstructs quintic equilibrium; no new all-order equilibrium or spectral correction is performed. Both trace and direction are scaled by the same complex amplitude.
- The multiplier stays fixed during each amplitude scan. Reference coefficients are evaluated at half the analytic lower radius to reduce high-order underflow, then ratios are converted to the original amplitude parameter. Probes outside the majorant disk are empirical; their failure is not a radius upper bound. Radial resolution and finite radial boundary are inherited from v58. The analytic disk is along the selected trace, not a multivariable radius.
