# V73 Two-sheet parity and crossover separation

{
  "classification": "FINITE_RADIAL_FROZEN_TRACE_TWO_SHEET_NUMERATOR_PARITY_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent": "population_geometry_v58",
    "parent_v72": "population_geometry_v72",
    "out_dir": "population_geometry_v73",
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
  "parent_v72": "2c98d3dd5aac5c044afc971ab9f0b3809e90b46a48315e89283f71677f060eb4",
  "rows": {
    "folds": 4,
    "jets": 224,
    "replay": 2240,
    "parity": 1120,
    "roots": 32,
    "separation": 10,
    "separation_fits": 4
  },
  "environment": {
    "python": "3.13.18",
    "numpy": "2.4.1",
    "scipy": "1.17.1"
  },
  "limitations": [
    "Finite radial and axial h/4 shell, fixed trace/multiplier. No independent continuum test.",
    "Signed scalar pole in aligned Euclidean eigenvector gauge; not vector parity or full inverse.",
    "Roots use resolved sign brackets and numerical solver; uncertainty proxies are heuristic, not certified.",
    "Gap affects pole parity but cannot move a numerator zero while nonzero.",
    "Odd numerator and coordinate decomposition depend on chosen local coordinate; exact symmetric finite difference partition."
  ]
}

## Separation fits
   Q   group   experiment  pairs  resolved_pairs relative_split_exponent  expected_exponent
 216 close90 frozen_trace      2               0                    None                0.5
 216    base frozen_trace      2               1                    None                0.5
1269 close90 frozen_trace      3               2                    None                0.5
1269    base frozen_trace      3               2                    None                0.5

## Root separation
   Q   group   experiment            source  symmetric_delta  delta_mean  delta_minus  delta_plus  signed_delta_split  relative_split  relative_t2_split  shape_split  coordinate_split  closure_error  relative_shape  relative_coordinate  leading_n5_relative  leading_odd_jet_relative  leading_coordinate_relative  leading_total_relative  delta_uncertainty_proxy  split_resolved
 216 close90 frozen_trace inject_0_opposite         0.003464    0.003468     0.003514    0.003421           -0.000093       -0.026886          -0.030726    -0.000107      1.344582e-05            0.0       -0.030763             0.003877            -0.030741                 -0.030741                     0.003749               -0.026991                 0.000040           False
 216 close90 frozen_trace inject_1_opposite         0.000866    0.000867     0.000872    0.000861           -0.000011       -0.013265          -0.015152    -0.000013      1.638613e-06            0.0       -0.015156             0.001891            -0.015370                 -0.015370                     0.001875               -0.013496                 0.000158           False
 216    base frozen_trace inject_0_opposite         0.003464    0.003476     0.003693    0.003260           -0.000434       -0.124760          -0.129904    -0.000452      1.853239e-05            0.0       -0.130091             0.005331            -0.129914                 -0.129914                     0.005182               -0.124732                 0.000059            True
 216    base frozen_trace inject_1_opposite         0.000866    0.000867     0.000894    0.000840           -0.000054       -0.062364          -0.064950    -0.000056      2.261956e-06            0.0       -0.064973             0.002609            -0.064957                 -0.064957                     0.002591               -0.062366                 0.000236           False
1269 close90 frozen_trace inject_0_opposite         0.003464    0.003476     0.003676    0.003275           -0.000401       -0.115336          -0.112523    -0.000392     -9.106375e-06            0.0       -0.112716            -0.002620            -0.112611                 -0.112611                    -0.002740               -0.115351                 0.000001            True
1269 close90 frozen_trace inject_1_opposite         0.000866    0.000867     0.000892    0.000842           -0.000050       -0.057674          -0.056295    -0.000049     -1.174564e-06            0.0       -0.056319            -0.001355            -0.056306                 -0.056306                    -0.001370               -0.057676                 0.000005            True
1269 close90 frozen_trace inject_2_opposite         0.000217    0.000217     0.000220    0.000213           -0.000006       -0.028758          -0.028071    -0.000006     -1.479552e-07            0.0       -0.028074            -0.000683            -0.028153                 -0.028153                    -0.000685               -0.028838                 0.000021           False
1269    base frozen_trace inject_0_opposite         0.003464    0.003475     0.003675    0.003276           -0.000399       -0.114735          -0.112308    -0.000391     -7.783389e-06            0.0       -0.112496            -0.002240            -0.112401                 -0.112401                    -0.002366               -0.114767                 0.000002            True
1269    base frozen_trace inject_1_opposite         0.000866    0.000867     0.000892    0.000842           -0.000050       -0.057382          -0.056191    -0.000049     -1.011770e-06            0.0       -0.056215            -0.001167            -0.056201                 -0.056201                    -0.001183               -0.057383                 0.000008            True
1269    base frozen_trace inject_2_opposite         0.000217    0.000217     0.000220    0.000214           -0.000006       -0.028687          -0.028095    -0.000006     -1.277244e-07            0.0       -0.028098            -0.000590            -0.028100                 -0.028100                    -0.000591               -0.028692                 0.000033           False
