# v81 static modal filtering audit

{
  "classification": "FINITE_RADIAL_FROZEN_TRACE_STATIC_MODAL_FILTERING_ATTRIBUTION_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent": "population_geometry_v58",
    "parent_v74": "population_geometry_v74",
    "parent_v80": "population_geometry_v80",
    "out_dir": "population_geometry_v81",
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
    "self_test": false
  },
  "parent_v80": "db9331aea33c2320d1a9b855d089f1f89d6200acc1b8ccf2216b3c16f49651cc",
  "rows": {
    "folds": 8,
    "vacuum_modes": 3200,
    "branch_checks": 480,
    "transfer": 6480,
    "attribution": 38880,
    "signed_channels": 38880,
    "orientation": 1620,
    "restart_windows": 7200,
    "parent_replay": 6240,
    "mesh_comparison": 864
  },
  "environment": {
    "python": "3.13.18",
    "numpy": "2.4.1",
    "scipy": "1.17.1"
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
Q    group   geometry  observable                                                                                                            
216  base    coarse    full_odd                            0.238546  1.322223         1.673278  102.272818         5.193673e-12  1.002172e-09
                       regular_odd                         0.512136  2.532821        13.375370  172.178314         1.156052e-11  1.003495e-09
                       regular_orthogonal_odd              0.466859  3.481964         7.654691  172.349268         1.138046e-11  1.037646e-09
             reference full_odd                            0.209697  1.314695         1.274415  102.692019         3.441542e-12  1.006001e-09
                       regular_odd                         0.504349  2.799765        14.025065  172.221572         2.626048e-11  1.006009e-09
                       regular_orthogonal_odd              0.472715  3.481300         7.655403  172.373531         2.625082e-11  1.038017e-09
     close90 coarse    full_odd                            0.204867  1.186130         1.271042   38.548385         5.129630e-12  4.450430e-10
                       regular_odd                         0.513122  3.005132        14.396112  172.502484         1.726154e-11  4.461301e-10
                       regular_orthogonal_odd              0.495010  3.958734         9.487614  172.660387         1.650926e-11  5.016796e-10
             reference full_odd                            0.192797  1.222341         1.077908   39.467062         2.781105e-12  4.554912e-10
                       regular_odd                         0.510503  3.322723        13.382433  172.555873         2.553590e-11  4.554983e-10
                       regular_orthogonal_odd              0.492854  3.958199         9.272809  172.691577         2.521272e-11  5.200672e-10
1269 base    coarse    full_odd                            0.188999  0.806829         1.635097   26.157668         4.532919e-12  1.061339e-10
                       regular_odd                         0.295448  1.619223         2.200908  168.979872         1.320634e-11  1.049749e-10
                       regular_orthogonal_odd              0.293392  2.027920         2.337282  168.733523         1.280052e-11  1.097533e-10
             reference full_odd                            0.142671  0.806882         1.158862   26.160100         4.644845e-12  3.908925e-10
                       regular_odd                         0.294101  1.766273         2.189657  169.014459         3.164813e-11  3.908916e-10
                       regular_orthogonal_odd              0.290948  2.027624         2.240785  168.784770         3.052059e-11  4.096116e-10
     close90 coarse    full_odd                            0.157655  0.808648         1.569947   23.674621         1.596466e-12  4.490867e-10
                       regular_odd                         0.297821  1.904047         2.426294  170.136488         7.776216e-12  3.553506e-10
                       regular_orthogonal_odd              0.293377  2.507311         2.341402  170.018991         7.781656e-12  3.398383e-10
             reference full_odd                            0.135961  0.808699         1.022359   23.676358         2.492498e-12  4.484937e-10
                       regular_odd                         0.294635  2.143840         2.429802  170.241263         2.134453e-11  3.447539e-10
                       regular_orthogonal_odd              0.291291  2.507037         2.279190  170.137996         2.131485e-11  3.293640e-10
