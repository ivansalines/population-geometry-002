# V59 results

   Q         L         K   K_flux  K_equilibrium  identity_error        common  common_resolved
 216 20.050125  7.306475 3.664591       3.641884    4.425416e-23  1.726125e-07             True
 216 22.556391  7.299651 3.654402       3.645249    4.073865e-23  1.134339e-08             True
 216 25.062657  7.296650 3.650175       3.646475    6.539897e-24  7.510549e-10             True
 216 27.568922  7.295322 3.648411       3.646911    1.126210e-22  5.001513e-11             True
 216 30.075188  7.294734 3.647671       3.647063    4.394942e-23  3.342980e-12             True
 216 35.087719  7.294360 3.647230       3.647130    1.004177e-22  1.501888e-14             True
1269 20.050125 14.472007 7.236624       7.235383    3.229938e-22  6.825816e-12             True
1269 22.556391 14.428385 7.214342       7.214043    6.192310e-22  9.873836e-14             True
1269 25.062657 14.405196 7.202634       7.202562    1.364944e-22  1.435087e-15             True
1269 27.568922 14.392542 7.196280       7.196262    5.421809e-22  2.081499e-17            False
1269 30.075188 14.385552 7.192778       7.192774    8.991940e-23  2.581338e-19            False
1269 35.087719 14.379579 7.189754       7.189824    8.491518e-23 -1.066772e-19            False

## Primary-window power fits
   Q                      window                observable  drop_first  n    slope  loo_min  loo_max  free_log_rms  fixed_power  fixed_coefficient  fixed_log_rms  min_signal_to_residual  same_sign
 216 1-5:incoming_face_amplitude                     split           0  6 2.000273 2.000147 2.000424      0.000318            2           7.297864       0.000579            1.450925e+07       True
 216 1-5:incoming_face_amplitude                common_raw           0  6 3.011998 3.008119 3.017346      0.010347            3          43.724452       0.023664            5.994397e+02       True
 216 1-5:incoming_face_amplitude            common_matched           0  6 3.004893 3.003984 3.006405      0.002670            3          15.654763       0.009079            2.173611e+02       True
 216 1-5:incoming_face_amplitude common_amplitude_mismatch           0  6 3.015931 3.010439 3.023385      0.014556            3          28.067175       0.031786            1.450925e+07       True
1269 1-5:incoming_face_amplitude                     split           0  6 2.000703 2.000453 2.001028      0.001015            2          14.410509       0.002198            4.492870e+01       True
1269 1-5:incoming_face_amplitude                common_raw           0  3 3.009013 3.007157 3.010870      0.001231            3          86.355358       0.010428            5.252968e+01       True
1269 1-5:incoming_face_amplitude            common_matched           0  3 3.009948 3.008168 3.011728      0.001180            3          49.702015       0.011489            3.019276e+01       True
1269 1-5:incoming_face_amplitude common_amplitude_mismatch           0  6 3.003935 3.002922 3.005311      0.004181            3          36.305203       0.011692            4.492870e+01       True

## Higher-channel contraction
   Q  n  measured_decay  predicted_decay  cubic_relative_decay  log_rms
 216  6        0.324183         0.327256              0.359146 0.006126
1269  6        0.233246         0.232815              0.561437 0.001138

## Limitations
- Existing v58 equilibria only; no new stationary solves, no new eigensolver, no continuum certification.
- Residual-based inclusion assumes the tracked odd branch; not a global eigenvalue certificate. The 10x gate is a diagnostic, not a rigorous uncertainty bound on equilibrium or discretization.
- Cross Green identity is exact for the discrete odd operators; contributions use approximate eigenvectors and measured equilibria.
- Derivative-based prediction assumes an approximate translation generator and ground-channel dominance. Doubling the direct term is an empirical hypothesis, not a derivation.
- Common shifts can be unresolved even if both individual eigenvalues are resolved. Amplitude-matched common shift depends on the fitted tail convention.
- Higher radial channels at fixed radial discretization can induce noninteger corrections to the quadratic coefficient. Cubic fits are not proof of an asymptotic expansion.
