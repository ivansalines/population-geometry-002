# v89 Active-set release and fixed-source antipodal audit

{
  "classification": "FINITE_RADIAL_STATIC_ACTIVE_SET_AND_SAME_SOURCE_OPPOSITE_WITNESS_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v88": "population_geometry_v88",
    "out_dir": "population_geometry_v89",
    "profile": "focused",
    "steps": 8,
    "cap_steps": 60,
    "radii": null,
    "floors": null,
    "self_test": false
  },
  "parent_v84_manifest": "db0ab4df0f545de8bb9bcbd5393083ed8509eefd84ca94a8b6dc957e47312116",
  "parent_v88_manifest": "08c5c4adee6ac01bd6be46ddbaa2bbfed7eb91913803d3388004a92210c034ec",
  "versions": {
    "python": "3.13.18",
    "scipy": "1.17.1",
    "numpy": "2.4.1",
    "pandas": "3.0.3"
  },
  "banks": 4,
  "radii": [
    0.0,
    0.0003,
    0.0005,
    0.001,
    0.0015,
    0.002,
    0.0025,
    0.003,
    0.0035,
    0.004,
    0.0045,
    0.005,
    0.0055,
    0.006,
    0.0065,
    0.007,
    0.0075,
    0.008,
    0.0085,
    0.009,
    0.0095,
    0.01,
    0.0105,
    0.011,
    0.0115,
    0.012,
    0.0125,
    0.013,
    0.0135,
    0.014,
    0.0145,
    0.015,
    0.0175,
    0.02,
    0.0225,
    0.025,
    0.0275,
    0.03,
    0.0325,
    0.035,
    0.0375,
    0.04,
    0.0425,
    0.045,
    0.0475,
    0.05,
    0.0525,
    0.055,
    0.0575,
    0.06,
    0.062,
    0.0625,
    0.064,
    0.065,
    0.0675,
    0.07,
    0.075,
    0.08,
    0.085,
    0.09,
    0.095,
    0.1
  ],
  "floors": [
    0.1,
    0.125,
    0.15,
    0.175,
    0.2,
    0.225,
    0.25,
    0.275,
    0.3,
    0.325,
    0.35,
    0.375,
    0.4,
    0.425,
    0.45,
    0.475,
    0.5
  ],
  "rows": {
    "surface": 4216,
    "floor_paths": 8432,
    "sign_events": 4635,
    "active_transitions": 221,
    "floor_summary": 68,
    "parent_replay": 372,
    "exchange_history": 42385,
    "adversarial_scenarios": 104814
  },
  "max_parent_replay_error": 4.2279473255746325e-09,
  "min_gain_margin": -6.362688154126772e-13,
  "maximum_network_closure_error": 8.094526951078451e-15,
  "max_oracle_gap": 2.129282372642649e-08,
  "unresolved_brackets": 0,
  "active_count": 3638,
  "same_source_opposite_near_1e3": 2053,
  "same_source_opposite_near_1e6": 1468,
  "opposite_ratio_exceeds_upper_tolerance": 0,
  "max_up_down_source_angle": 0.007217442067101173,
  "max_up_down_relative_upper_difference": 4.6769065624332204e-07,
  "negative_price_estimates_gt_1e_6": 0,
  "limitations": [
    "Static frozen-state radial transfer; no physical hysteresis or nonlinear evolution.",
    "Local two-direction efficiency-floor continuation with common reference seeds; finite candidate selection is not a global minimax certificate.",
    "Active/slack labels are numerical primal slack, not proven KKT activity or multiplier; price differences are finite differences of retained estimates.",
    "Opposite cap witnesses are evaluated at exactly the retained source; local feasible lower estimates, not an upper bound on the opposite cap or proof of its infeasibility.",
    "Near-antipodal pairs within tolerance are numerical near-maximizers, not proof of exact degeneracy.",
    "Quadratic eigenspace and trust KKT readouts at the retained witness ratio are float64 diagnostics; gauge of individual eigenvectors not physically meaningful.",
    "Cross-source Gram terms describe signed norm contributions, not dynamical energy transfer.",
    "All sign and active-state events are sampled brackets; no continuity or certified root inference.",
    "Four selected reference banks by default; optional paired and v88 profiles."
  ]
}

                active_count  reinversions  same_source_opposite_near_1e3  same_source_opposite_near_1e6
min_efficiency                                                                                          
0.100                     44            36                            244                            226
0.125                    145            25                            244                            222
0.150                    157            16                            240                            215
0.175                    181            13                            237                            202
0.200                    197             8                            228                            183
0.225                    215             5                            216                            154
0.250                    229             0                            192                            111
0.275                    240             0                            155                             62
0.300                    246             0                            116                             50
0.325                    248             0                             64                             24
0.350                    248             0                             51                             19
0.375                    248             0                             32                              0
0.400                    248             0                             21                              0
0.425                    248             0                             13                              0
0.450                    248             0                              0                              0
0.475                    248             0                              0                              0
0.500                    248             0                              0                              0

## Independent checks
{
  "rows": 18,
  "max_physical_error": 1.0929412512346082e-10,
  "max_absolute_leakage_error": 7.685452274586169e-11,
  "max_signed_slice_scaled_error": 1.9729635821211322e-09,
  "scope": "retained source, nominal, full-ball witness and opposite candidate, selected 4% cells; all six signed slices"
}
