# V71 conditioning and transport

{
  "classification": "FINITE_RADIAL_FROZEN_TRACE_AXIAL_TRANSPORT_CONDITIONING_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent": "population_geometry_v58",
    "parent_v70": "population_geometry_v70",
    "out_dir": "population_geometry_v71",
    "q": [
      216,
      1269
    ],
    "cases": [
      "close90",
      "base"
    ],
    "shell_length": 40.0,
    "deltas": [
      0.01,
      0.003,
      0.001,
      0.0003,
      0.0001,
      3e-05,
      1e-05,
      1e-06
    ],
    "self_test": false,
    "synthetic_output": null
  },
  "parent_v70": "d4e3c1975df9cf9286471a9751360b09c9fe8159f9ac1cabc2e0a28ebe32de7c",
  "rows": {
    "folds": 16,
    "conditioning": 1600,
    "subspace_transport": 56,
    "source_design": 46,
    "source_coefficients": 828,
    "source_transport": 124,
    "responses": 1984,
    "scaling_fits": 248
  },
  "environment": {
    "python": "3.13.18",
    "numpy": "2.4.1",
    "scipy": "1.17.1"
  },
  "limitations": [
    "Only axial refinement, radial grid fixed. Frozen physical trace at last archived node; no interior recomputation.",
    "h4 excluded from construction, but all_diagnostic SVD uses h4 only for reporting. Archived equilibrium experiment is two-grid only.",
    "Force metric fixed on reference grid; actual force norms measured on each grid. No target reprojection.",
    "Row-normalized constraints; numerical rank depends on tolerance and reference Gram whitening.",
    "Resolution floor heuristic; no certification of fourth-order exponent or continuum limit."
  ]
}

                                                      count    median       min       max
Q    experiment           grid source                                                    
216  archived_equilibrium h    joint_opt_k3               2  1.000351  0.981949  1.018754
                               joint_opt_k4_tol1e-05      2 -0.502889 -0.505633 -0.500145
                               joint_opt_k4_tol1e-07      2  1.501194  1.444189  1.558199
                               joint_opt_k4_tol1e-09      2  1.501194  1.444189  1.558199
                               joint_opt_k4_tol1e-11      2  1.501194  1.444189  1.558199
                               reference_anchor_k4        2  1.499784  1.420583  1.578986
                               reference_opt_k4           2  1.501032  1.437846  1.564218
                          h2   joint_opt_k3               2  1.000276  0.985247  1.015304
                               joint_opt_k4_tol1e-05      2 -0.497560 -0.498930 -0.496190
                               joint_opt_k4_tol1e-07      2  1.501197  1.444144  1.558250
                               joint_opt_k4_tol1e-09      2  1.501197  1.444144  1.558250
                               joint_opt_k4_tol1e-11      2  1.501197  1.444144  1.558250
                               reference_anchor_k4        2 -0.500042 -0.502366 -0.497719
                               reference_opt_k4           2 -0.500058 -0.502771 -0.497344
     frozen_trace         h    joint_opt_k3               4  0.999929  0.982802  1.017673
                               joint_opt_k4_tol1e-05      4 -0.501236 -0.517746 -0.496464
                               joint_opt_k4_tol1e-07      4  1.501328  1.444004  1.558439
                               joint_opt_k4_tol1e-09      4  1.501328  1.444004  1.558439
                               joint_opt_k4_tol1e-11      4  1.501328  1.444004  1.558439
                               reference_anchor_k4        4  1.492505  1.420583  1.578986
                               reference_opt_k4           4  1.498148  1.437846  1.564218
                               richardson_opt_k4          4 -0.500233 -0.507411 -0.493592
                          h2   joint_opt_k3               4  1.000185  0.983093  1.016763
                               joint_opt_k4_tol1e-05      4 -0.498676 -0.501053 -0.488010
                               joint_opt_k4_tol1e-07      4  1.501398  1.443801  1.558321
                               joint_opt_k4_tol1e-09      4  1.501398  1.443801  1.558321
                               joint_opt_k4_tol1e-11      4  1.501398  1.443801  1.558321
                               reference_anchor_k4        4 -0.500055 -0.506792 -0.493095
                               reference_opt_k4           4 -0.500063 -0.507899 -0.491946
                               richardson_opt_k4          4 -0.500446 -0.508216 -0.494234
                          h4   joint_opt_k3               4  0.317980  0.224787  0.379927
                               joint_opt_k4_tol1e-05      4 -0.499097 -0.503524 -0.489394
                               joint_opt_k4_tol1e-07      4 -0.262229 -0.292319 -0.233013
                               joint_opt_k4_tol1e-09      4 -0.262229 -0.292319 -0.233013
                               joint_opt_k4_tol1e-11      4 -0.262229 -0.292319 -0.233013
                               reference_anchor_k4        4 -0.500079 -0.506843 -0.493138
                               reference_opt_k4           4 -0.500083 -0.507991 -0.492013
                               richardson_opt_k4          4 -0.501312 -0.511498 -0.496871
1269 archived_equilibrium h    joint_opt_k3               2  1.000026  0.981642  1.018410
                               joint_opt_k4_tol1e-05      2 -0.495081 -0.501506 -0.488656
                               joint_opt_k4_tol1e-07      2  1.498909  1.440449  1.557368
                               joint_opt_k4_tol1e-09      2  1.498909  1.440449  1.557368
                               joint_opt_k4_tol1e-11      2  1.498909  1.440449  1.557368
                               reference_anchor_k4        2  1.500637  1.452024  1.549250
                               reference_opt_k4           2  1.500242  1.456509  1.543975
                          h2   joint_opt_k3               2  1.000028  0.981624  1.018432
                               joint_opt_k4_tol1e-05      2 -0.504868 -0.509223 -0.500514
                               joint_opt_k4_tol1e-07      2  1.498912  1.440503  1.557322
                               joint_opt_k4_tol1e-09      2  1.498912  1.440503  1.557322
                               joint_opt_k4_tol1e-11      2  1.498912  1.440503  1.557322
                               reference_anchor_k4        2 -0.499886 -0.499948 -0.499824
                               reference_opt_k4           2 -0.499760 -0.500813 -0.498706
     frozen_trace         h    joint_opt_k3               4  0.999763  0.982372  1.017762
                               joint_opt_k4_tol1e-05      4 -0.500414 -0.507300 -0.480845
                               joint_opt_k4_tol1e-07      4  1.498875  1.399677  1.593311
                               joint_opt_k4_tol1e-09      4  1.498875  1.399677  1.593311
                               joint_opt_k4_tol1e-11      4  1.498875  1.399677  1.593311
                               reference_anchor_k4        4  1.500976  1.452024  1.549250
                               reference_opt_k4           4  1.500242  1.456062  1.544367
                               richardson_opt_k4          4 -0.500492 -0.502581 -0.498343
                          h2   joint_opt_k3               4  0.999764  0.982378  1.017759
                               joint_opt_k4_tol1e-05      4 -0.502734 -0.516115 -0.492059
                               joint_opt_k4_tol1e-07      4  1.498840  1.400088  1.592917
                               joint_opt_k4_tol1e-09      4  1.498840  1.400088  1.592917
                               joint_opt_k4_tol1e-11      4  1.498840  1.400088  1.592917
                               reference_anchor_k4        4 -0.499988 -0.500402 -0.499649
                               reference_opt_k4           4 -0.499811 -0.501880 -0.497903
                               richardson_opt_k4          4 -0.501377 -0.503494 -0.498908
                          h4   joint_opt_k3               4  0.509220  0.371323  0.687810
                               joint_opt_k4_tol1e-05      4 -0.500542 -0.512410 -0.494392
                               joint_opt_k4_tol1e-07      4 -0.018643 -0.107488  0.040698
                               joint_opt_k4_tol1e-09      4 -0.018643 -0.107488  0.040698
                               joint_opt_k4_tol1e-11      4 -0.018643 -0.107488  0.040698
                               reference_anchor_k4        4 -0.500037 -0.500440 -0.499695
                               reference_opt_k4           4 -0.499889 -0.501960 -0.497954
                               richardson_opt_k4          4 -0.504787 -0.507810 -0.501211
