# V78 Spatial deformation transport

{
  "classification": "FINITE_RADIAL_FROZEN_TRACE_QUASISTATIC_SPATIAL_TRANSPORT_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent": "population_geometry_v58",
    "parent_v74": "population_geometry_v74",
    "parent_v76": "population_geometry_v76",
    "out_dir": "population_geometry_v78",
    "q": [
      216,
      1269
    ],
    "cases": [
      "close90",
      "base"
    ],
    "self_test": false,
    "synthetic_output": null
  },
  "parent_v76": "8d810545274d176b1d7de1357fda67e00e6771456679087fbfc73b2a2e8dd427",
  "parent_v74": "85e7024ea6f9817d0a070ce4617aab1dac68e4ebf9d45a165d1ba201999bbc04",
  "rows": {
    "folds": 4,
    "branch_checks": 72,
    "parity_profiles": 288,
    "axial_profiles": 459648,
    "radial_channels": 115200,
    "spatial_bands": 2016,
    "scaling_fits": 192,
    "root_field_checks": 48
  },
  "environment": {
    "python": "3.13.18",
    "numpy": "2.4.1",
    "scipy": "1.17.1"
  },
  "limitations": [
    "Finite radial and axial h/4 shell; fixed base trace shape/multiplier.",
    "Root motion changes trace amplitude, while the body-source probe holds p fixed; these are distinct experiments.",
    "Even/odd refers to matched distance on the two sheets, not spatial reflection.",
    "Spatial norm is not energy or flux. No time, velocity, causal propagation or nutation established.",
    "Inherited root resolution flags are proxies, not interval certificates. Full/regular/pole response fits are exploratory; no independent mesh refinement."
  ]
}

## Scaling
   Q   group   experiment  observable parity       measure  max_delta  levels  exponent  expected_exponent
 216 close90 frozen_trace        full   even weighted_norm      0.036       9 -0.000836                NaN
 216 close90 frozen_trace        full   even      far_norm      0.036       9  0.000721                NaN
 216 close90 frozen_trace        full   even weighted_norm      0.018       7 -0.000517                NaN
 216 close90 frozen_trace        full   even      far_norm      0.018       7  0.000435                NaN
 216 close90 frozen_trace        full   even weighted_norm      0.009       5 -0.000333                NaN
 216 close90 frozen_trace        full   even      far_norm      0.009       5  0.000276                NaN
 216 close90 frozen_trace        full    odd weighted_norm      0.036       9  0.492941                NaN
 216 close90 frozen_trace        full    odd      far_norm      0.036       9  0.501876                NaN
 216 close90 frozen_trace        full    odd weighted_norm      0.018       7  0.495653                NaN
 216 close90 frozen_trace        full    odd      far_norm      0.018       7  0.501197                NaN
 216 close90 frozen_trace        full    odd weighted_norm      0.009       5  0.497207                NaN
 216 close90 frozen_trace        full    odd      far_norm      0.009       5  0.500782                NaN
 216 close90 frozen_trace        pole   even weighted_norm      0.036       9  2.016254                NaN
 216 close90 frozen_trace        pole   even      far_norm      0.036       9  2.026899                NaN
 216 close90 frozen_trace        pole   even weighted_norm      0.018       7  2.010298                NaN
 216 close90 frozen_trace        pole   even      far_norm      0.018       7  2.016960                NaN
 216 close90 frozen_trace        pole   even weighted_norm      0.009       5  2.006920                NaN
 216 close90 frozen_trace        pole   even      far_norm      0.009       5  2.011221                NaN
 216 close90 frozen_trace        pole    odd weighted_norm      0.036       9  2.484631                NaN
 216 close90 frozen_trace        pole    odd      far_norm      0.036       9  2.494780                NaN
 216 close90 frozen_trace        pole    odd weighted_norm      0.018       7  2.472328                NaN
 216 close90 frozen_trace        pole    odd      far_norm      0.018       7  2.482270                NaN
 216 close90 frozen_trace        pole    odd weighted_norm      0.009       5  2.456099                NaN
 216 close90 frozen_trace        pole    odd      far_norm      0.009       5  2.467753                NaN
 216 close90 frozen_trace     regular   even weighted_norm      0.036       9 -0.000836                NaN
 216 close90 frozen_trace     regular   even      far_norm      0.036       9  0.000721                NaN
 216 close90 frozen_trace     regular   even weighted_norm      0.018       7 -0.000517                NaN
 216 close90 frozen_trace     regular   even      far_norm      0.018       7  0.000435                NaN
 216 close90 frozen_trace     regular   even weighted_norm      0.009       5 -0.000333                NaN
 216 close90 frozen_trace     regular   even      far_norm      0.009       5  0.000276                NaN
 216 close90 frozen_trace     regular    odd weighted_norm      0.036       9  0.492940                NaN
 216 close90 frozen_trace     regular    odd      far_norm      0.036       9  0.501867                NaN
 216 close90 frozen_trace     regular    odd weighted_norm      0.018       7  0.495653                NaN
 216 close90 frozen_trace     regular    odd      far_norm      0.018       7  0.501193                NaN
 216 close90 frozen_trace     regular    odd weighted_norm      0.009       5  0.497207                NaN
 216 close90 frozen_trace     regular    odd      far_norm      0.009       5  0.500781                NaN
 216 close90 frozen_trace root_motion   even weighted_norm      0.036       3  1.100312                1.0
 216 close90 frozen_trace root_motion   even      far_norm      0.036       3  1.228309                NaN
 216 close90 frozen_trace root_motion   even weighted_norm      0.018       1       NaN                1.0
 216 close90 frozen_trace root_motion   even      far_norm      0.018       1       NaN                NaN
 216 close90 frozen_trace root_motion   even weighted_norm      0.009       0       NaN                1.0
 216 close90 frozen_trace root_motion   even      far_norm      0.009       0       NaN                NaN
 216 close90 frozen_trace root_motion    odd weighted_norm      0.036       3  1.608422                1.5
 216 close90 frozen_trace root_motion    odd      far_norm      0.036       3  1.646229                NaN
 216 close90 frozen_trace root_motion    odd weighted_norm      0.018       1       NaN                1.5
 216 close90 frozen_trace root_motion    odd      far_norm      0.018       1       NaN                NaN
 216 close90 frozen_trace root_motion    odd weighted_norm      0.009       0       NaN                1.5
 216 close90 frozen_trace root_motion    odd      far_norm      0.009       0       NaN                NaN
 216    base frozen_trace        full   even weighted_norm      0.036       9 -0.000615                NaN
 216    base frozen_trace        full   even      far_norm      0.036       9 -0.000254                NaN
 216    base frozen_trace        full   even weighted_norm      0.018       7 -0.000380                NaN
 216    base frozen_trace        full   even      far_norm      0.018       7 -0.000164                NaN
 216    base frozen_trace        full   even weighted_norm      0.009       5 -0.000245                NaN
 216    base frozen_trace        full   even      far_norm      0.009       5 -0.000107                NaN
 216    base frozen_trace        full    odd weighted_norm      0.036       9  0.495092                NaN
 216    base frozen_trace        full    odd      far_norm      0.036       9  0.501092                NaN
 216    base frozen_trace        full    odd weighted_norm      0.018       7  0.496982                NaN
 216    base frozen_trace        full    odd      far_norm      0.018       7  0.500669                NaN
 216    base frozen_trace        full    odd weighted_norm      0.009       5  0.498062                NaN
 216    base frozen_trace        full    odd      far_norm      0.009       5  0.500428                NaN
 216    base frozen_trace        pole   even weighted_norm      0.036       9  2.019960                NaN
 216    base frozen_trace        pole   even      far_norm      0.036       9  2.031038                NaN
 216    base frozen_trace        pole   even weighted_norm      0.018       7  2.013244                NaN
 216    base frozen_trace        pole   even      far_norm      0.018       7  2.020155                NaN
 216    base frozen_trace        pole   even weighted_norm      0.009       5  2.009697                NaN
 216    base frozen_trace        pole   even      far_norm      0.009       5  2.014108                NaN
 216    base frozen_trace        pole    odd weighted_norm      0.036       9  2.434620                NaN
 216    base frozen_trace        pole    odd      far_norm      0.036       9  2.453080                NaN
 216    base frozen_trace        pole    odd weighted_norm      0.018       7  2.403777                NaN
 216    base frozen_trace        pole    odd      far_norm      0.018       7  2.424802                NaN
 216    base frozen_trace        pole    odd weighted_norm      0.009       5  2.358266                NaN
 216    base frozen_trace        pole    odd      far_norm      0.009       5  2.385467                NaN
 216    base frozen_trace     regular   even weighted_norm      0.036       9 -0.000615                NaN
 216    base frozen_trace     regular   even      far_norm      0.036       9 -0.000254                NaN
 216    base frozen_trace     regular   even weighted_norm      0.018       7 -0.000380                NaN
 216    base frozen_trace     regular   even      far_norm      0.018       7 -0.000164                NaN
 216    base frozen_trace     regular   even weighted_norm      0.009       5 -0.000245                NaN
 216    base frozen_trace     regular   even      far_norm      0.009       5 -0.000107                NaN
 216    base frozen_trace     regular    odd weighted_norm      0.036       9  0.495092                NaN
 216    base frozen_trace     regular    odd      far_norm      0.036       9  0.501091                NaN
 216    base frozen_trace     regular    odd weighted_norm      0.018       7  0.496982                NaN
 216    base frozen_trace     regular    odd      far_norm      0.018       7  0.500668                NaN
 216    base frozen_trace     regular    odd weighted_norm      0.009       5  0.498062                NaN
 216    base frozen_trace     regular    odd      far_norm      0.009       5  0.500428                NaN
 216    base frozen_trace root_motion   even weighted_norm      0.036       1       NaN                1.0
 216    base frozen_trace root_motion   even      far_norm      0.036       1       NaN                NaN
 216    base frozen_trace root_motion   even weighted_norm      0.018       0       NaN                1.0
 216    base frozen_trace root_motion   even      far_norm      0.018       0       NaN                NaN
 216    base frozen_trace root_motion   even weighted_norm      0.009       0       NaN                1.0
 216    base frozen_trace root_motion   even      far_norm      0.009       0       NaN                NaN
 216    base frozen_trace root_motion    odd weighted_norm      0.036       1       NaN                1.5
 216    base frozen_trace root_motion    odd      far_norm      0.036       1       NaN                NaN
 216    base frozen_trace root_motion    odd weighted_norm      0.018       0       NaN                1.5
 216    base frozen_trace root_motion    odd      far_norm      0.018       0       NaN                NaN
 216    base frozen_trace root_motion    odd weighted_norm      0.009       0       NaN                1.5
 216    base frozen_trace root_motion    odd      far_norm      0.009       0       NaN                NaN
1269 close90 frozen_trace        full   even weighted_norm      0.036       9 -0.001302                NaN
1269 close90 frozen_trace        full   even      far_norm      0.036       9  0.004319                NaN
1269 close90 frozen_trace        full   even weighted_norm      0.018       7 -0.000806                NaN
1269 close90 frozen_trace        full   even      far_norm      0.018       7  0.002669                NaN
1269 close90 frozen_trace        full   even weighted_norm      0.009       5 -0.000520                NaN
1269 close90 frozen_trace        full   even      far_norm      0.009       5  0.001718                NaN
1269 close90 frozen_trace        full    odd weighted_norm      0.036       9  0.493747                NaN
1269 close90 frozen_trace        full    odd      far_norm      0.036       9  0.503237                NaN
1269 close90 frozen_trace        full    odd weighted_norm      0.018       7  0.496122                NaN
1269 close90 frozen_trace        full    odd      far_norm      0.018       7  0.501993                NaN
1269 close90 frozen_trace        full    odd weighted_norm      0.009       5  0.497500                NaN
1269 close90 frozen_trace        full    odd      far_norm      0.009       5  0.501280                NaN
1269 close90 frozen_trace        pole   even weighted_norm      0.036       9  2.005901                NaN
1269 close90 frozen_trace        pole   even      far_norm      0.036       9  2.030164                NaN
1269 close90 frozen_trace        pole   even weighted_norm      0.018       7  2.003702                NaN
1269 close90 frozen_trace        pole   even      far_norm      0.018       7  2.019070                NaN
1269 close90 frozen_trace        pole   even weighted_norm      0.009       5  2.002411                NaN
1269 close90 frozen_trace        pole   even      far_norm      0.009       5  2.012422                NaN
1269 close90 frozen_trace        pole    odd weighted_norm      0.036       9  2.491886                NaN
1269 close90 frozen_trace        pole    odd      far_norm      0.036       9  2.505438                NaN
1269 close90 frozen_trace        pole    odd weighted_norm      0.018       7  2.490034                NaN
1269 close90 frozen_trace        pole    odd      far_norm      0.018       7  2.500200                NaN
1269 close90 frozen_trace        pole    odd weighted_norm      0.009       5  2.486468                NaN
1269 close90 frozen_trace        pole    odd      far_norm      0.009       5  2.495531                NaN
1269 close90 frozen_trace     regular   even weighted_norm      0.036       9 -0.001301                NaN
1269 close90 frozen_trace     regular   even      far_norm      0.036       9  0.004333                NaN
1269 close90 frozen_trace     regular   even weighted_norm      0.018       7 -0.000806                NaN
1269 close90 frozen_trace     regular   even      far_norm      0.018       7  0.002673                NaN
1269 close90 frozen_trace     regular   even weighted_norm      0.009       5 -0.000520                NaN
1269 close90 frozen_trace     regular   even      far_norm      0.009       5  0.001719                NaN
1269 close90 frozen_trace     regular    odd weighted_norm      0.036       9  0.493750                NaN
1269 close90 frozen_trace     regular    odd      far_norm      0.036       9  0.503283                NaN
1269 close90 frozen_trace     regular    odd weighted_norm      0.018       7  0.496124                NaN
1269 close90 frozen_trace     regular    odd      far_norm      0.018       7  0.502008                NaN
1269 close90 frozen_trace     regular    odd weighted_norm      0.009       5  0.497500                NaN
1269 close90 frozen_trace     regular    odd      far_norm      0.009       5  0.501285                NaN
1269 close90 frozen_trace root_motion   even weighted_norm      0.036       5  1.012648                1.0
1269 close90 frozen_trace root_motion   even      far_norm      0.036       5  1.138019                NaN
1269 close90 frozen_trace root_motion   even weighted_norm      0.018       3  1.007935                1.0
1269 close90 frozen_trace root_motion   even      far_norm      0.018       3  1.096991                NaN
1269 close90 frozen_trace root_motion   even weighted_norm      0.009       1       NaN                1.0
1269 close90 frozen_trace root_motion   even      far_norm      0.009       1       NaN                NaN
1269 close90 frozen_trace root_motion    odd weighted_norm      0.036       5  1.520559                1.5
1269 close90 frozen_trace root_motion    odd      far_norm      0.036       5  1.563427                NaN
1269 close90 frozen_trace root_motion    odd weighted_norm      0.018       3  1.514098                1.5
1269 close90 frozen_trace root_motion    odd      far_norm      0.018       3  1.543658                NaN
1269 close90 frozen_trace root_motion    odd weighted_norm      0.009       1       NaN                1.5
1269 close90 frozen_trace root_motion    odd      far_norm      0.009       1       NaN                NaN
1269    base frozen_trace        full   even weighted_norm      0.036       9 -0.000702                NaN
1269    base frozen_trace        full   even      far_norm      0.036       9  0.001288                NaN
1269    base frozen_trace        full   even weighted_norm      0.018       7 -0.000435                NaN
1269    base frozen_trace        full   even      far_norm      0.018       7  0.000799                NaN
1269    base frozen_trace        full   even weighted_norm      0.009       5 -0.000280                NaN
1269    base frozen_trace        full   even      far_norm      0.009       5  0.000515                NaN
1269    base frozen_trace        full    odd weighted_norm      0.036       9  0.495930                NaN
1269    base frozen_trace        full    odd      far_norm      0.036       9  0.502480                NaN
1269    base frozen_trace        full    odd weighted_norm      0.018       7  0.497475                NaN
1269    base frozen_trace        full    odd      far_norm      0.018       7  0.501543                NaN
1269    base frozen_trace        full    odd weighted_norm      0.009       5  0.498371                NaN
1269    base frozen_trace        full    odd      far_norm      0.009       5  0.500996                NaN
1269    base frozen_trace        pole   even weighted_norm      0.036       9  2.004508                NaN
1269    base frozen_trace        pole   even      far_norm      0.036       9  2.026823                NaN
1269    base frozen_trace        pole   even weighted_norm      0.018       7  2.002817                NaN
1269    base frozen_trace        pole   even      far_norm      0.018       7  2.016906                NaN
1269    base frozen_trace        pole   even weighted_norm      0.009       5  2.001807                NaN
1269    base frozen_trace        pole   even      far_norm      0.009       5  2.010976                NaN
1269    base frozen_trace        pole    odd weighted_norm      0.036       9  2.498434                NaN
1269    base frozen_trace        pole    odd      far_norm      0.036       9  2.509214                NaN
1269    base frozen_trace        pole    odd weighted_norm      0.018       7  2.499101                NaN
1269    base frozen_trace        pole    odd      far_norm      0.018       7  2.505776                NaN
1269    base frozen_trace        pole    odd weighted_norm      0.009       5  2.499509                NaN
1269    base frozen_trace        pole    odd      far_norm      0.009       5  2.503779                NaN
1269    base frozen_trace     regular   even weighted_norm      0.036       9 -0.000702                NaN
1269    base frozen_trace     regular   even      far_norm      0.036       9  0.001290                NaN
1269    base frozen_trace     regular   even weighted_norm      0.018       7 -0.000435                NaN
1269    base frozen_trace     regular   even      far_norm      0.018       7  0.000800                NaN
1269    base frozen_trace     regular   even weighted_norm      0.009       5 -0.000280                NaN
1269    base frozen_trace     regular   even      far_norm      0.009       5  0.000516                NaN
1269    base frozen_trace     regular    odd weighted_norm      0.036       9  0.495933                NaN
1269    base frozen_trace     regular    odd      far_norm      0.036       9  0.502504                NaN
1269    base frozen_trace     regular    odd weighted_norm      0.018       7  0.497476                NaN
1269    base frozen_trace     regular    odd      far_norm      0.018       7  0.501550                NaN
1269    base frozen_trace     regular    odd weighted_norm      0.009       5  0.498372                NaN
1269    base frozen_trace     regular    odd      far_norm      0.009       5  0.500998                NaN
1269    base frozen_trace root_motion   even weighted_norm      0.036       5  1.000054                1.0
1269    base frozen_trace root_motion   even      far_norm      0.036       5  1.119556                NaN
1269    base frozen_trace root_motion   even weighted_norm      0.018       3  0.999488                1.0
1269    base frozen_trace root_motion   even      far_norm      0.018       3  1.084011                NaN
1269    base frozen_trace root_motion   even weighted_norm      0.009       1       NaN                1.0
1269    base frozen_trace root_motion   even      far_norm      0.009       1       NaN                NaN
1269    base frozen_trace root_motion    odd weighted_norm      0.036       5  1.510120                1.5
1269    base frozen_trace root_motion    odd      far_norm      0.036       5  1.551107                NaN
1269    base frozen_trace root_motion    odd weighted_norm      0.018       3  1.507026                1.5
1269    base frozen_trace root_motion    odd      far_norm      0.018       3  1.535255                NaN
1269    base frozen_trace root_motion    odd weighted_norm      0.009       1       NaN                1.5
1269    base frozen_trace root_motion    odd      far_norm      0.009       1       NaN                NaN

## Prefactors
   Q   group   experiment   fold_p  radial_cells  axial_cells        h  shell_length  source_norm  preconditioned_source_norm  source_support_end  field_scale  affine_replay_error  parent_jet_error  chart_inverse_error  center_prefactor  halfwidth_prefactor  root_even_prefactor_norm  root_odd_prefactor_norm
 216 close90 frozen_trace 1.003773           400         1596 0.025063          40.0     0.456699                    0.376124                 8.0     0.613220         1.669530e-14      1.150535e-14         6.206335e-17         -0.441632            -0.250000                  0.183883                 0.448957
 216    base frozen_trace 1.003788           400         1596 0.025063          40.0     1.366936                    2.057352                 8.0     0.622535         8.219940e-15      1.220424e-15         6.206335e-17         -1.019081            -0.528967                  0.383670                 0.983510
1269 close90 frozen_trace 1.002374           400         1596 0.025063          40.0     3.119614                    1.994351                 8.0     0.571730         9.895934e-15      1.265099e-15         8.326673e-17         -0.641005            -0.490758                  0.413811                 0.917598
1269    base frozen_trace 1.002576           400         1596 0.025063          40.0     5.220812                    1.914097                 8.0     0.587856         6.122463e-15      1.016119e-15         0.000000e+00         -0.556391            -0.488598                  0.399659                 0.861441
