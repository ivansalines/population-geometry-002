# v81 static modal filtering audit

{
  "classification": "FINITE_RADIAL_FROZEN_TRACE_STATIC_MODAL_FILTERING_ATTRIBUTION_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent": "population_geometry_v58",
    "parent_v74": "population_geometry_v74",
    "parent_v80": "population_geometry_v80",
    "out_dir": "preflight/synthetic",
    "q": [
      216,
      1269
    ],
    "cases": [
      "close90",
      "base"
    ],
    "deltas": [
      0.036,
      0.018,
      0.009,
      0.006
    ],
    "self_test": true
  },
  "parent_v80": "db9331aea33c2320d1a9b855d089f1f89d6200acc1b8ccf2216b3c16f49651cc",
  "rows": {
    "folds": 2,
    "vacuum_modes": 12,
    "branch_checks": 96,
    "transfer": 888,
    "attribution": 5328,
    "signed_channels": 5328,
    "orientation": 168,
    "restart_windows": 768,
    "parent_replay": 1056,
    "mesh_comparison": 186
  },
  "environment": {
    "python": "3.13.5",
    "numpy": "2.3.5",
    "scipy": "1.17.0"
  },
  "limitations": [
    "Static matched-linear far closure; no time, energy or causal propagation.",
    "Full odd equation is decomposed into sheet-mean and sheet-contrast potentials, each split into radial diagonal and off-diagonal contributions.",
    "Pole removal and fold projection are nonlocal bookkeeping terms, not physical local interactions.",
    "Anchor snapped to first grid node at or beyond support; compare equal node distances.",
    "All vector norms use all radial channels; signed CSV retains first six. No interval resolution certificate; small defects can be ill-conditioned.",
    "Fixed radial grid; reference and coarser axial grid only."
  ]
}

## Transfer summary (descriptive)
                                             vacuum_relative_error           vacuum_angle_deg             closure_scaled_error              
                                                            median       max           median         max               median           max
Q group     geometry  observable                                                                                                            
0 synthetic coarse    full_odd                            0.212512  0.838866         1.169881   30.576718         4.346707e-12  4.190677e-09
                      regular_odd                         0.384814  6.634364         6.288376  172.280129         8.736605e-12  4.200982e-09
                      regular_orthogonal_odd              0.374242  2.910742        10.669611  171.523129         8.677475e-12  4.195827e-09
            reference full_odd                            0.234959  0.847116         1.114274   31.949692         2.946781e-12  5.164635e-09
                      regular_odd                         0.385957  8.311609         6.480282  172.403605         5.218812e-12  5.164639e-09
                      regular_orthogonal_odd              0.375329  3.390923        10.137645  171.694678         5.197326e-12  5.153112e-09
