# v80 static transfer audit

{
  "classification": "FINITE_RADIAL_FROZEN_TRACE_SAMPLED_STATIC_TRANSFER_KERNEL_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent": "population_geometry_v58",
    "parent_v74": "population_geometry_v74",
    "parent_v79": "population_geometry_v79",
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
  "parent_v79": "6922f113ae58e3440df3e84889f09b126a7d74a6ce620d79763628e90c7fc519",
  "rows": {
    "folds": 2,
    "source_catalog": 26,
    "branch_checks": 104,
    "attenuation": 312,
    "signed_kernel": 6336,
    "attenuation_fits": 144,
    "shape_comparison": 288,
    "superposition": 12,
    "parent_replay": 39,
    "mesh_comparison": 78,
    "kernel_mesh_comparison": 264
  },
  "environment": {
    "python": "3.13.5",
    "numpy": "2.3.5",
    "scipy": "1.17.0"
  },
  "limitations": [
    "Static inverse, not retarded Green function; no time, flux or energy.",
    "Finite sampled bump kernel (not delta impulse or complete operator); two input and up to six signed output channels.",
    "Global pole removal and fold-mode projection are nonlocal; only full branch responses obey homogeneous physical equation beyond source.",
    "Reference and coarser axial grid only; same radial grid, same trace/multiplier; no radial convergence.",
    "Slice interpolation linear in signed modal coefficients, divided by sqrt(h) and force norm. Normalization at source edge may be ill-conditioned; raw gain retained.",
    "Effective exponential fit is descriptive, not a spectral proof. No numerical resolution certificate for very small odd differences."
  ]
}

## Effective attenuation (descriptive)
 Q     group   experiment  geometry  target_delta   source             observable  xi_low  xi_high  points  effective_decay  vacuum_kappa0
 0 synthetic frozen_trace reference         0.036 original               full_odd     0.5        2       3         0.426246       0.298385
 0 synthetic frozen_trace reference         0.036 original               full_odd     2.0        4       3         0.462927       0.298385
 0 synthetic frozen_trace reference         0.036 original               full_odd     4.0        8       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.036   narrow               full_odd     0.5        2       3         0.028364       0.298385
 0 synthetic frozen_trace reference         0.036   narrow               full_odd     2.0        4       3         0.119030       0.298385
 0 synthetic frozen_trace reference         0.036   narrow               full_odd     4.0        8       3         0.231290       0.298385
 0 synthetic frozen_trace reference         0.036  shifted               full_odd     0.5        2       3         0.268518       0.298385
 0 synthetic frozen_trace reference         0.036  shifted               full_odd     2.0        4       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.036  shifted               full_odd     4.0        8       0              NaN       0.298385
 0 synthetic frozen_trace reference         0.036    broad               full_odd     0.5        2       3         0.285317       0.298385
 0 synthetic frozen_trace reference         0.036    broad               full_odd     2.0        4       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.036    broad               full_odd     4.0        8       0              NaN       0.298385
 0 synthetic frozen_trace reference         0.036 original            regular_odd     0.5        2       3         0.426245       0.298385
 0 synthetic frozen_trace reference         0.036 original            regular_odd     2.0        4       3         0.462925       0.298385
 0 synthetic frozen_trace reference         0.036 original            regular_odd     4.0        8       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.036   narrow            regular_odd     0.5        2       3         0.333608       0.298385
 0 synthetic frozen_trace reference         0.036   narrow            regular_odd     2.0        4       3         0.286986       0.298385
 0 synthetic frozen_trace reference         0.036   narrow            regular_odd     4.0        8       3         0.175188       0.298385
 0 synthetic frozen_trace reference         0.036  shifted            regular_odd     0.5        2       3         0.260828       0.298385
 0 synthetic frozen_trace reference         0.036  shifted            regular_odd     2.0        4       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.036  shifted            regular_odd     4.0        8       0              NaN       0.298385
 0 synthetic frozen_trace reference         0.036    broad            regular_odd     0.5        2       3         0.415487       0.298385
 0 synthetic frozen_trace reference         0.036    broad            regular_odd     2.0        4       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.036    broad            regular_odd     4.0        8       0              NaN       0.298385
 0 synthetic frozen_trace reference         0.036 original regular_orthogonal_odd     0.5        2       3         0.418027       0.298385
 0 synthetic frozen_trace reference         0.036 original regular_orthogonal_odd     2.0        4       3         0.447100       0.298385
 0 synthetic frozen_trace reference         0.036 original regular_orthogonal_odd     4.0        8       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.036   narrow regular_orthogonal_odd     0.5        2       3         0.299352       0.298385
 0 synthetic frozen_trace reference         0.036   narrow regular_orthogonal_odd     2.0        4       3         0.198781       0.298385
 0 synthetic frozen_trace reference         0.036   narrow regular_orthogonal_odd     4.0        8       3         0.172304       0.298385
 0 synthetic frozen_trace reference         0.036  shifted regular_orthogonal_odd     0.5        2       3         0.261209       0.298385
 0 synthetic frozen_trace reference         0.036  shifted regular_orthogonal_odd     2.0        4       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.036  shifted regular_orthogonal_odd     4.0        8       0              NaN       0.298385
 0 synthetic frozen_trace reference         0.036    broad regular_orthogonal_odd     0.5        2       3         0.421414       0.298385
 0 synthetic frozen_trace reference         0.036    broad regular_orthogonal_odd     2.0        4       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.036    broad regular_orthogonal_odd     4.0        8       0              NaN       0.298385
 0 synthetic frozen_trace reference         0.024 original               full_odd     0.5        2       3         0.426623       0.298385
 0 synthetic frozen_trace reference         0.024 original               full_odd     2.0        4       3         0.463343       0.298385
 0 synthetic frozen_trace reference         0.024 original               full_odd     4.0        8       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.024   narrow               full_odd     0.5        2       3         0.037689       0.298385
 0 synthetic frozen_trace reference         0.024   narrow               full_odd     2.0        4       3         0.130764       0.298385
 0 synthetic frozen_trace reference         0.024   narrow               full_odd     4.0        8       3         0.237480       0.298385
 0 synthetic frozen_trace reference         0.024  shifted               full_odd     0.5        2       3         0.273036       0.298385
 0 synthetic frozen_trace reference         0.024  shifted               full_odd     2.0        4       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.024  shifted               full_odd     4.0        8       0              NaN       0.298385
 0 synthetic frozen_trace reference         0.024    broad               full_odd     0.5        2       3         0.283410       0.298385
 0 synthetic frozen_trace reference         0.024    broad               full_odd     2.0        4       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.024    broad               full_odd     4.0        8       0              NaN       0.298385
 0 synthetic frozen_trace reference         0.024 original            regular_odd     0.5        2       3         0.426622       0.298385
 0 synthetic frozen_trace reference         0.024 original            regular_odd     2.0        4       3         0.463342       0.298385
 0 synthetic frozen_trace reference         0.024 original            regular_odd     4.0        8       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.024   narrow            regular_odd     0.5        2       3         0.332765       0.298385
 0 synthetic frozen_trace reference         0.024   narrow            regular_odd     2.0        4       3         0.290328       0.298385
 0 synthetic frozen_trace reference         0.024   narrow            regular_odd     4.0        8       3         0.179688       0.298385
 0 synthetic frozen_trace reference         0.024  shifted            regular_odd     0.5        2       3         0.261907       0.298385
 0 synthetic frozen_trace reference         0.024  shifted            regular_odd     2.0        4       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.024  shifted            regular_odd     4.0        8       0              NaN       0.298385
 0 synthetic frozen_trace reference         0.024    broad            regular_odd     0.5        2       3         0.417727       0.298385
 0 synthetic frozen_trace reference         0.024    broad            regular_odd     2.0        4       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.024    broad            regular_odd     4.0        8       0              NaN       0.298385
 0 synthetic frozen_trace reference         0.024 original regular_orthogonal_odd     0.5        2       3         0.418482       0.298385
 0 synthetic frozen_trace reference         0.024 original regular_orthogonal_odd     2.0        4       3         0.447649       0.298385
 0 synthetic frozen_trace reference         0.024 original regular_orthogonal_odd     4.0        8       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.024   narrow regular_orthogonal_odd     0.5        2       3         0.299385       0.298385
 0 synthetic frozen_trace reference         0.024   narrow regular_orthogonal_odd     2.0        4       3         0.204301       0.298385
 0 synthetic frozen_trace reference         0.024   narrow regular_orthogonal_odd     4.0        8       3         0.175717       0.298385
 0 synthetic frozen_trace reference         0.024  shifted regular_orthogonal_odd     0.5        2       3         0.262418       0.298385
 0 synthetic frozen_trace reference         0.024  shifted regular_orthogonal_odd     2.0        4       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.024  shifted regular_orthogonal_odd     4.0        8       0              NaN       0.298385
 0 synthetic frozen_trace reference         0.024    broad regular_orthogonal_odd     0.5        2       3         0.423853       0.298385
 0 synthetic frozen_trace reference         0.024    broad regular_orthogonal_odd     2.0        4       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.024    broad regular_orthogonal_odd     4.0        8       0              NaN       0.298385
 0 synthetic frozen_trace reference         0.012 original               full_odd     0.5        2       3         0.426987       0.298385
 0 synthetic frozen_trace reference         0.012 original               full_odd     2.0        4       3         0.463736       0.298385
 0 synthetic frozen_trace reference         0.012 original               full_odd     4.0        8       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.012   narrow               full_odd     0.5        2       3         0.048909       0.298385
 0 synthetic frozen_trace reference         0.012   narrow               full_odd     2.0        4       3         0.143142       0.298385
 0 synthetic frozen_trace reference         0.012   narrow               full_odd     4.0        8       3         0.243932       0.298385
 0 synthetic frozen_trace reference         0.012  shifted               full_odd     0.5        2       3         0.290963       0.298385
 0 synthetic frozen_trace reference         0.012  shifted               full_odd     2.0        4       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.012  shifted               full_odd     4.0        8       0              NaN       0.298385
 0 synthetic frozen_trace reference         0.012    broad               full_odd     0.5        2       3         0.282260       0.298385
 0 synthetic frozen_trace reference         0.012    broad               full_odd     2.0        4       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.012    broad               full_odd     4.0        8       0              NaN       0.298385
 0 synthetic frozen_trace reference         0.012 original            regular_odd     0.5        2       3         0.426986       0.298385
 0 synthetic frozen_trace reference         0.012 original            regular_odd     2.0        4       3         0.463736       0.298385
 0 synthetic frozen_trace reference         0.012 original            regular_odd     4.0        8       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.012   narrow            regular_odd     0.5        2       3         0.331970       0.298385
 0 synthetic frozen_trace reference         0.012   narrow            regular_odd     2.0        4       3         0.293697       0.298385
 0 synthetic frozen_trace reference         0.012   narrow            regular_odd     4.0        8       3         0.184177       0.298385
 0 synthetic frozen_trace reference         0.012  shifted            regular_odd     0.5        2       3         0.262978       0.298385
 0 synthetic frozen_trace reference         0.012  shifted            regular_odd     2.0        4       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.012  shifted            regular_odd     4.0        8       0              NaN       0.298385
 0 synthetic frozen_trace reference         0.012    broad            regular_odd     0.5        2       3         0.419920       0.298385
 0 synthetic frozen_trace reference         0.012    broad            regular_odd     2.0        4       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.012    broad            regular_odd     4.0        8       0              NaN       0.298385
 0 synthetic frozen_trace reference         0.012 original regular_orthogonal_odd     0.5        2       3         0.418921       0.298385
 0 synthetic frozen_trace reference         0.012 original regular_orthogonal_odd     2.0        4       3         0.448171       0.298385
 0 synthetic frozen_trace reference         0.012 original regular_orthogonal_odd     4.0        8       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.012   narrow regular_orthogonal_odd     0.5        2       3         0.299450       0.298385
 0 synthetic frozen_trace reference         0.012   narrow regular_orthogonal_odd     2.0        4       3         0.209745       0.298385
 0 synthetic frozen_trace reference         0.012   narrow regular_orthogonal_odd     4.0        8       3         0.179129       0.298385
 0 synthetic frozen_trace reference         0.012  shifted regular_orthogonal_odd     0.5        2       3         0.263637       0.298385
 0 synthetic frozen_trace reference         0.012  shifted regular_orthogonal_odd     2.0        4       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.012  shifted regular_orthogonal_odd     4.0        8       0              NaN       0.298385
 0 synthetic frozen_trace reference         0.012    broad regular_orthogonal_odd     0.5        2       3         0.426213       0.298385
 0 synthetic frozen_trace reference         0.012    broad regular_orthogonal_odd     2.0        4       1              NaN       0.298385
 0 synthetic frozen_trace reference         0.012    broad regular_orthogonal_odd     4.0        8       0              NaN       0.298385
 0 synthetic frozen_trace    coarse         0.036 original               full_odd     0.5        2       3         0.430122       0.298352
 0 synthetic frozen_trace    coarse         0.036 original               full_odd     2.0        4       3         0.470562       0.298352
 0 synthetic frozen_trace    coarse         0.036 original               full_odd     4.0        8       1              NaN       0.298352
 0 synthetic frozen_trace    coarse         0.036   narrow               full_odd     0.5        2       3         0.029079       0.298352
 0 synthetic frozen_trace    coarse         0.036   narrow               full_odd     2.0        4       3         0.118944       0.298352
 0 synthetic frozen_trace    coarse         0.036   narrow               full_odd     4.0        8       3         0.230246       0.298352
 0 synthetic frozen_trace    coarse         0.036  shifted               full_odd     0.5        2       3         0.257358       0.298352
 0 synthetic frozen_trace    coarse         0.036  shifted               full_odd     2.0        4       1              NaN       0.298352
 0 synthetic frozen_trace    coarse         0.036  shifted               full_odd     4.0        8       0              NaN       0.298352
 0 synthetic frozen_trace    coarse         0.036    broad               full_odd     0.5        2       3         0.284266       0.298352
 0 synthetic frozen_trace    coarse         0.036    broad               full_odd     2.0        4       1              NaN       0.298352
 0 synthetic frozen_trace    coarse         0.036    broad               full_odd     4.0        8       0              NaN       0.298352
 0 synthetic frozen_trace    coarse         0.036 original            regular_odd     0.5        2       3         0.427119       0.298352
 0 synthetic frozen_trace    coarse         0.036 original            regular_odd     2.0        4       3         0.463139       0.298352
 0 synthetic frozen_trace    coarse         0.036 original            regular_odd     4.0        8       1              NaN       0.298352
 0 synthetic frozen_trace    coarse         0.036   narrow            regular_odd     0.5        2       3         0.331407       0.298352
 0 synthetic frozen_trace    coarse         0.036   narrow            regular_odd     2.0        4       3         0.296185       0.298352
 0 synthetic frozen_trace    coarse         0.036   narrow            regular_odd     4.0        8       3         0.178068       0.298352
 0 synthetic frozen_trace    coarse         0.036  shifted            regular_odd     0.5        2       3         0.253675       0.298352
 0 synthetic frozen_trace    coarse         0.036  shifted            regular_odd     2.0        4       1              NaN       0.298352
 0 synthetic frozen_trace    coarse         0.036  shifted            regular_odd     4.0        8       0              NaN       0.298352
 0 synthetic frozen_trace    coarse         0.036    broad            regular_odd     0.5        2       3         0.412920       0.298352
 0 synthetic frozen_trace    coarse         0.036    broad            regular_odd     2.0        4       1              NaN       0.298352
 0 synthetic frozen_trace    coarse         0.036    broad            regular_odd     4.0        8       0              NaN       0.298352
 0 synthetic frozen_trace    coarse         0.036 original regular_orthogonal_odd     0.5        2       3         0.419716       0.298352
 0 synthetic frozen_trace    coarse         0.036 original regular_orthogonal_odd     2.0        4       3         0.448269       0.298352
 0 synthetic frozen_trace    coarse         0.036 original regular_orthogonal_odd     4.0        8       1              NaN       0.298352
 0 synthetic frozen_trace    coarse         0.036   narrow regular_orthogonal_odd     0.5        2       3         0.300133       0.298352
 0 synthetic frozen_trace    coarse         0.036   narrow regular_orthogonal_odd     2.0        4       3         0.210510       0.298352
 0 synthetic frozen_trace    coarse         0.036   narrow regular_orthogonal_odd     4.0        8       3         0.173600       0.298352
 0 synthetic frozen_trace    coarse         0.036  shifted regular_orthogonal_odd     0.5        2       3         0.253725       0.298352
 0 synthetic frozen_trace    coarse         0.036  shifted regular_orthogonal_odd     2.0        4       1              NaN       0.298352
 0 synthetic frozen_trace    coarse         0.036  shifted regular_orthogonal_odd     4.0        8       0              NaN       0.298352
 0 synthetic frozen_trace    coarse         0.036    broad regular_orthogonal_odd     0.5        2       3         0.418658       0.298352
 0 synthetic frozen_trace    coarse         0.036    broad regular_orthogonal_odd     2.0        4       1              NaN       0.298352
 0 synthetic frozen_trace    coarse         0.036    broad regular_orthogonal_odd     4.0        8       0              NaN       0.298352
