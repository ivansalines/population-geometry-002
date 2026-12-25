# V66 all-order exterior convergence audit

   Q    case         L       dz  multiplier                                                     source  potential_gap_min  trace_physical_max  majorant_ball  majorant_radius_lower  majorant_contraction  unit_trace_inside_bound  coefficient_scale  shell_length  long_shell_length
 216 close90 11.027569 0.100251    0.941521 v58_authenticated_seed_cropped_if_close_not_reequilibrated           0.098479            0.018730       0.047069               1.283605              0.989659                     True           0.641803          40.0          50.025063
1269 close90 11.027569 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated           0.284779            0.008595       0.128463               7.770878              0.989122                     True           3.885439          40.0          50.025063

## Finite-order radius estimates (not certificates)
   Q    case         L       dz  multiplier                                                     source          observable  window  radius_estimate  ratio_intercept      fit_rms  last_ratio_radius
 216 close90 11.027569 0.100251    0.941521 v58_authenticated_seed_cropped_if_close_not_reequilibrated          field_face       4        13.243449         0.075509 2.832514e-06          14.819596
 216 close90 11.027569 0.100251    0.941521 v58_authenticated_seed_cropped_if_close_not_reequilibrated          field_face       8        13.192453         0.075801 2.765607e-05          14.819596
 216 close90 11.027569 0.100251    0.941521 v58_authenticated_seed_cropped_if_close_not_reequilibrated          field_face      12        13.065091         0.076540 1.653396e-04          14.819596
 216 close90 11.027569 0.100251    0.941521 v58_authenticated_seed_cropped_if_close_not_reequilibrated        tangent_face       4        13.191506         0.075806 4.562412e-06          13.893544
 216 close90 11.027569 0.100251    0.941521 v58_authenticated_seed_cropped_if_close_not_reequilibrated        tangent_face       8        13.107129         0.076294 4.684982e-05          13.893544
 216 close90 11.027569 0.100251    0.941521 v58_authenticated_seed_cropped_if_close_not_reequilibrated        tangent_face      12        12.858171         0.077772 3.509195e-04          13.893544
 216 close90 11.027569 0.100251    0.941521 v58_authenticated_seed_cropped_if_close_not_reequilibrated         field_shell       4        13.327088         0.075035 4.808637e-07          14.740705
 216 close90 11.027569 0.100251    0.941521 v58_authenticated_seed_cropped_if_close_not_reequilibrated         field_shell       8        13.318063         0.075086 4.872369e-06          14.740705
 216 close90 11.027569 0.100251    0.941521 v58_authenticated_seed_cropped_if_close_not_reequilibrated         field_shell      12        13.287112         0.075261 4.422420e-05          14.740705
 216 close90 11.027569 0.100251    0.941521 v58_authenticated_seed_cropped_if_close_not_reequilibrated absolute_projection       4        13.243377         0.075509 2.847841e-06          14.819279
 216 close90 11.027569 0.100251    0.941521 v58_authenticated_seed_cropped_if_close_not_reequilibrated absolute_projection       8        13.191905         0.075804 2.795584e-05          14.819279
 216 close90 11.027569 0.100251    0.941521 v58_authenticated_seed_cropped_if_close_not_reequilibrated absolute_projection      12        13.060705         0.076566 1.715520e-04          14.819279
1269 close90 11.027569 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated          field_face       4        87.026342         0.011491 9.293402e-08          96.833721
1269 close90 11.027569 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated          field_face       8        87.059291         0.011486 1.010359e-06          96.833721
1269 close90 11.027569 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated          field_face      12        87.797777         0.011390 2.303877e-05          96.833721
1269 close90 11.027569 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated        tangent_face       4        86.730256         0.011530 2.975515e-07          90.779710
1269 close90 11.027569 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated        tangent_face       8        86.611024         0.011546 1.111998e-06          90.779710
1269 close90 11.027569 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated        tangent_face      12        86.993062         0.011495 1.303208e-05          90.779710
1269 close90 11.027569 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated         field_shell       4        87.111210         0.011480 2.068835e-07          96.586074
1269 close90 11.027569 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated         field_shell       8        86.924996         0.011504 2.409792e-06          96.586074
1269 close90 11.027569 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated         field_shell      12        86.558879         0.011553 9.553250e-06          96.586074
1269 close90 11.027569 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated absolute_projection       4        87.004949         0.011494 1.140840e-07          96.846317
1269 close90 11.027569 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated absolute_projection       8        87.018221         0.011492 7.932255e-07          96.846317
1269 close90 11.027569 0.100251    0.755221 v58_authenticated_seed_cropped_if_close_not_reequilibrated absolute_projection      12        87.735384         0.011398 2.284799e-05          96.846317

## Limitations
- The analytic majorant applies to the exact discrete exterior operator at fixed multiplier and fixed radial grid, with matched linear far closure or the decaying infinite exterior. Floating-point inputs and computed values are not interval certified. It gives a sufficient lower bound, not an actual radius.
- Norm ratios, root indicators and Domb-Sykes intercepts are finite-order diagnostics, not upper/lower bounds. Norm projections may mask cancellations. Failed direct Picard solves are not singularities.
- Direct nonlinear and tangent solves use a finite exterior with matched linear far closure; two lengths quantify truncation sensitivity. The error indicator is not a rigorous forward bound. No claim of infinite-order numerical evaluation, global equilibrium transparency or continuum neutral eigenvalue.
- By default traces are cropped v58 seeds, not re-equilibrated v65 fields. Optional replay reconstructs quintic equilibrium; no new all-order equilibrium or spectral correction is performed. Both trace and direction are scaled by the same complex amplitude.
- The multiplier stays fixed during each amplitude scan. Reference coefficients are evaluated at half the analytic lower radius to reduce high-order underflow, then ratios are converted to the original amplitude parameter. Probes outside the majorant disk are empirical; their failure is not a radius upper bound. Radial resolution and finite radial boundary are inherited from v58. The analytic disk is along the selected trace, not a multivariable radius.
