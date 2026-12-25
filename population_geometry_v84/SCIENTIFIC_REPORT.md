# v84 joint source cooperation

{
  "classification": "FINITE_RADIAL_STATIC_JOINT_SOURCE_COOPERATION_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent": "population_geometry_v58",
    "parent_v82": "population_geometry_v82",
    "parent_v83": "population_geometry_v83",
    "out_dir": "population_geometry_v84",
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
    "levels": [
      0.01,
      0.025,
      0.05,
      0.1,
      0.125,
      0.2,
      0.3,
      0.5,
      0.75,
      0.9,
      1.0
    ],
    "verify": true,
    "self_test": false
  },
  "rows": {
    "folds": 8,
    "branch_checks": 960,
    "source_metric": 8,
    "parent_replay": 80,
    "bank_matrices": 5760,
    "gram_matrices": 216000,
    "frontier": 7920,
    "single_frontier": 31680,
    "cancellation": 47520,
    "spectra": 17280,
    "nullspaces": 4800,
    "nullspace_overlap": 3840,
    "independent_checks": 150,
    "mesh_comparison": 1584
  },
  "optimizer_status_counts": {
    "numerically_resolved": 5038,
    "bound_loose": 2832,
    "higher_threshold_fallback": 50
  },
  "monotonicity_violations_gt_1e_8": 0,
  "max_physical_error": 2.0081766755143987e-10,
  "max_parent_replay": 1.2805496338035934e-13,
  "max_cancellation_closure": 2.6528712752655016e-15,
  "max_independent_bank_scaled_error": 5.097324740601406e-11,
  "limitations": [
    "Static fixed states, trace, multiplier; regular orthogonal odd only.",
    "Four disjoint compact bumps with six radial modes each. Euclidean weighted forcing norm, checked orthonormal.",
    "Common tail z>8.5 and common planes z=10,14; not the source-relative v83 tail except center 8.",
    "QR factors evaluated from full radial fields, not reconstructed from separate Grams.",
    "Joint and single compared at same absolute slice gain using joint maximum; no single is feasible above its capacity.",
    "Optimizer lower estimates are floating-point diagnostics; sampled direct solves only. Feasible higher-threshold/single-source candidates retained when better; fallback status and raw objective archived.",
    "Fixed radial resolution; reference/coarse axial checks."
  ]
}

## Median objective leakage and improvement
                                    objective_leakage  cooperation_improvement
Q    group   region min_efficiency                                            
216  base    slice  0.010                    0.020454                 2.846108
                    0.025                    0.047669                 1.593916
                    0.050                    0.132886                 1.335445
                    0.100                    0.305446                 1.238923
                    0.125                    0.384461                 1.204718
                    0.200                    0.594913                 1.174520
                    0.300                    0.887391                 1.118814
                    0.500                    1.044198                 1.108768
                    0.750                    1.850011                 1.231112
                    0.900                    3.275695                 1.572142
                    1.000                   12.293975                      NaN
             tail   0.010                    0.087946                 2.423607
                    0.025                    0.111002                 1.859891
                    0.050                    0.180112                 1.576343
                    0.100                    0.364419                 1.298948
                    0.125                    0.439044                 1.247740
                    0.200                    0.646404                 1.160289
                    0.300                    0.872302                 1.107493
                    0.500                    1.045383                 1.095266
                    0.750                    1.544031                 1.178942
                    0.900                    2.525230                 1.257982
                    1.000                    7.957018                      NaN
             whole  0.010                    0.149580                 1.685909
                    0.025                    0.153452                 1.707882
                    0.050                    0.207659                 1.503366
                    0.100                    0.392821                 1.327575
                    0.125                    0.467236                 1.298009
                    0.200                    0.642406                 1.253254
                    0.300                    0.824970                 1.204747
                    0.500                    1.023542                 1.187207
                    0.750                    1.391788                 1.328519
                    0.900                    1.996670                 1.430270
                    1.000                    4.917958                      NaN
     close90 slice  0.010                    0.021986                 2.649980
                    0.025                    0.050451                 1.553320
                    0.050                    0.137825                 1.314666
                    0.100                    0.314631                 1.226781
                    0.125                    0.394066                 1.195190
                    0.200                    0.607477                 1.166028
                    0.300                    0.898968                 1.112340
                    0.500                    1.051447                 1.105916
                    0.750                    1.864349                 1.228139
                    0.900                    3.291844                 1.436238
                    1.000                   12.548494                      NaN
             tail   0.010                    0.089686                 2.413451
                    0.025                    0.112599                 1.855727
                    0.050                    0.186197                 1.563401
                    0.100                    0.372539                 1.290391
                    0.125                    0.448195                 1.239297
                    0.200                    0.658600                 1.153398
                    0.300                    0.882925                 1.102194
                    0.500                    1.050993                 1.091602
                    0.750                    1.546576                 1.184490
                    0.900                    2.588993                 1.234248
                    1.000                    8.143072                      NaN
             whole  0.010                    0.151041                 1.693693
                    0.025                    0.155587                 1.657577
                    0.050                    0.214307                 1.478595
                    0.100                    0.402340                 1.319598
                    0.125                    0.477327                 1.291166
                    0.200                    0.653288                 1.247658
                    0.300                    0.835808                 1.197299
                    0.500                    1.030363                 1.180394
                    0.750                    1.395599                 1.341194
                    0.900                    2.053906                 1.383799
                    1.000                    5.110003                      NaN
1269 base    slice  0.010                    0.052116                 1.448298
                    0.025                    0.133770                 1.345666
                    0.050                    0.259878                 1.249226
                    0.100                    0.500519                 1.169410
                    0.125                    0.584826                 1.148242
                    0.200                    0.782240                 1.104235
                    0.300                    0.961896                 1.063549
                    0.500                    1.157994                 1.102002
                    0.750                    1.843321                 1.283721
                    0.900                    2.921217                 1.490192
                    1.000                    9.206511                      NaN
             tail   0.010                    0.150495                 1.510540
                    0.025                    0.202924                 1.414387
                    0.050                    0.356677                 1.301146
                    0.100                    0.573612                 1.197323
                    0.125                    0.649653                 1.163075
                    0.200                    0.822829                 1.095446
                    0.300                    0.966042                 1.062279
                    0.500                    1.140167                 1.088128
                    0.750                    1.482669                 1.197219
                    0.900                    2.393917                 1.288133
                    1.000                    5.464177                      NaN
             whole  0.010                    0.217170                 1.750394
                    0.025                    0.252443                 1.684053
                    0.050                    0.400468                 1.412805
                    0.100                    0.584890                 1.318785
                    0.125                    0.648374                 1.289615
                    0.200                    0.787394                 1.227911
                    0.300                    0.909623                 1.182252
                    0.500                    1.086703                 1.166991
                    0.750                    1.346018                 1.391106
                    0.900                    1.811758                 1.624952
                    1.000                    3.147232                      NaN
     close90 slice  0.010                    0.057150                 1.365294
                    0.025                    0.154467                 1.282002
                    0.050                    0.287323                 1.228922
                    0.100                    0.536958                 1.146708
                    0.125                    0.620986                 1.128454
                    0.200                    0.816843                 1.088251
                    0.300                    0.982403                 1.055414
                    0.500                    1.176879                 1.101879
                    0.750                    1.889243                 1.293214
                    0.900                    3.053500                 1.512886
                    1.000                    9.701841                      NaN
             tail   0.010                    0.158213                 1.467484
                    0.025                    0.221518                 1.410046
                    0.050                    0.386276                 1.278947
                    0.100                    0.606263                 1.174581
                    0.125                    0.681571                 1.142996
                    0.200                    0.850424                 1.081602
                    0.300                    0.986377                 1.055518
                    0.500                    1.165492                 1.086394
                    0.750                    1.567931                 1.198360
                    0.900                    2.505333                 1.288525
                    1.000                    5.720762                      NaN
             whole  0.010                    0.222681                 1.681921
                    0.025                    0.273414                 1.605123
                    0.050                    0.432206                 1.371620
                    0.100                    0.618215                 1.288706
                    0.125                    0.681769                 1.259846
                    0.200                    0.818431                 1.201357
                    0.300                    0.937043                 1.164926
                    0.500                    1.114338                 1.158652
                    0.750                    1.421117                 1.407434
                    0.900                    1.914569                 1.640462
                    1.000                    3.427320                      NaN
