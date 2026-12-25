# v87 Adversarial minimax mobility

{
  "classification": "FINITE_RADIAL_STATIC_LOCAL_ADVERSARIAL_EXCHANGE_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent_v84": "../population_geometry_v84",
    "parent_v86": "../population_geometry_v86",
    "out_dir": "preflight/real_subset",
    "subset": true,
    "self_test": false,
    "steps": 12
  },
  "parent_v84_manifest": "db0ab4df0f545de8bb9bcbd5393083ed8509eefd84ca94a8b6dc957e47312116",
  "parent_v86_manifest": "912f77d7fc39e453780a014c9d8896d6b013cf96d3906237fb48e7b376982a4c",
  "rows": {
    "robust_frontier": 21,
    "exchange_history": 59,
    "adversarial_scenarios": 87,
    "parent_replay": 14
  },
  "status_counts": {
    "exchange_improved": 7
  },
  "max_replay_error": 3.486447242018187e-14,
  "max_oracle_gap": 4.720562740700984e-08,
  "min_gain_margin": 0.01933816821641013,
  "limitations": [
    "Additive Euclidean ball only; block model deferred.",
    "Fixed states, radial resolution, projected regular orthogonal odd field.",
    "Nominal unit forcing, perturbed forcing not renormalized.",
    "Nonconvex local epigraph exchange; no global minimax certificate.",
    "Full-ball trust-region primal/dual estimates in float64, not interval certificates.",
    "Near-active cuts are sampled historical witnesses, not proof of multiple exact maximizers."
  ]
}

## Median refined ratios
Q     target_channel  error  strategy     
216   0               0.003  gain_repaired    0.022733
                             minimax          0.014961
                             robust           0.015064
                      0.010  gain_repaired    0.066607
                             minimax          0.034240
                             robust           0.035105
                      0.030  gain_repaired    0.161946
                             minimax          0.072397
                             robust           0.072951
1269  0               0.003  gain_repaired    0.053241
                             minimax          0.031353
                             robust           0.031946
                      0.010  gain_repaired    0.152768
                             minimax          0.066967
                             robust           0.067122
                      0.030  gain_repaired    0.352309
                             minimax          0.125922
                             robust           0.127431
      1               0.030  gain_repaired    1.569653
                             minimax          0.576082
                             robust           2.370204
