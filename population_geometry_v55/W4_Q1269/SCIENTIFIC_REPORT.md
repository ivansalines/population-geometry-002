# V55 finite-horizon findings

Q=1269; weighted tangent parity error 2.18e-16; local Ritz eigenvalues [-0.4113850482747574, -0.4062374969864382, -0.3544664011069727, -0.3265694033794165, -0.3080853614698717, -0.2398354059638075, -0.2088110986034322, 3.8919745298099384e-08].

   Q               state   dt  elapsed  initial_force  final_force         path  net_displacement  last_half_path  half_sample_elapsed  floor_path  renorm_path  final_gamma  final_transverse_rate  final_mode_fraction conditional_remaining_path
1269 historical_terminal 0.20     32.0   4.998008e-08 2.922711e-11 2.089495e-07      2.088983e-07    4.901434e-09                 16.0         0.0 6.549525e-15    -0.241359               2.881848             0.883555                       None
1269 historical_terminal 0.10     32.0   4.998008e-08 2.683675e-11 2.089609e-07      2.089083e-07    4.698977e-09                 16.0         0.0 1.426360e-14    -0.242204               3.140542             0.879196                       None
1269 historical_terminal 0.05     32.0   4.998008e-08 2.569123e-11 2.089664e-07      2.089131e-07    4.598572e-09                 16.0         0.0 3.137952e-14    -0.243096               3.407327             0.876889                       None
1269    refined_terminal 0.05     32.0   4.997646e-08 2.569133e-11 2.089672e-07      2.089139e-07    4.598590e-09                 16.0         0.0 2.271979e-14    -0.243048               3.370705             0.876889                       None

Limitations:
- Local Ritz windows do not certify global spectral stability or a slow manifold.
- Finite horizon and step refinement do not certify infinite-time path exhaustion.
- Numerical relaxation is not physical soliton time.
- Frozen-operator linearly implicit integrator is first order; no adaptive solver feedback.
- Conditional tail estimate assumes persistence of local exponential decay and direction; below noise floor it is withheld.
- Projection coefficients use one frozen refined-terminal basis; drift at later times is not bounded.
