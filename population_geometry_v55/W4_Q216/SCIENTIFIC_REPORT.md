# V55 finite-horizon findings

Q=216; weighted tangent parity error 2.19e-16; local Ritz eigenvalues [-0.24863899281059793, -0.19369367065060017, -0.16480128123740692, -0.1473633892642856, -0.12847976521779922, -0.08862552494166039, 1.7955852439549558e-05].

  Q               state   dt  elapsed  initial_force  final_force         path  net_displacement  last_half_path  half_sample_elapsed  floor_path  renorm_path  final_gamma  final_transverse_rate  final_mode_fraction conditional_remaining_path
216 historical_terminal 0.20     32.0   4.991205e-08 3.001242e-09 5.292819e-07      5.292818e-07    1.042318e-07                 16.0         0.0 2.402677e-15    -0.088626               0.028451                  1.0                       None
216 historical_terminal 0.10     32.0   4.991205e-08 2.964411e-09 5.296974e-07      5.296974e-07    1.037975e-07                 16.0         0.0 2.137324e-15    -0.088626               0.028929                  1.0                       None
216 historical_terminal 0.05     32.0   4.991205e-08 2.946005e-09 5.299051e-07      5.299051e-07    1.035784e-07                 16.0         0.0 3.520397e-15    -0.088626               0.029458                  1.0                       None
216    refined_terminal 0.05     32.0   4.990933e-08 2.946005e-09 5.299051e-07      5.299051e-07    1.035784e-07                 16.0         0.0 1.648426e-15    -0.088626               0.028966                  1.0                       None

Limitations:
- Local Ritz windows do not certify global spectral stability or a slow manifold.
- Finite horizon and step refinement do not certify infinite-time path exhaustion.
- Numerical relaxation is not physical soliton time.
- Frozen-operator linearly implicit integrator is first order; no adaptive solver feedback.
- Conditional tail estimate assumes persistence of local exponential decay and direction; below noise floor it is withheld.
- Projection coefficients use one frozen refined-terminal basis; drift at later times is not bounded.
