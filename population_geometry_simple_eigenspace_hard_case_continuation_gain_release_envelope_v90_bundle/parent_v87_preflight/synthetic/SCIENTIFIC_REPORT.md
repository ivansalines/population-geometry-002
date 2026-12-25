# v87 Adversarial minimax mobility

{
  "classification": "FINITE_RADIAL_STATIC_LOCAL_ADVERSARIAL_EXCHANGE_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent_v84": "population_geometry_v84",
    "parent_v86": "population_geometry_v86",
    "out_dir": "preflight/synthetic",
    "subset": false,
    "self_test": true,
    "steps": 12
  },
  "parent_v84_manifest": "13e0e51df48f832d7eba12cbfc094895ab85ea28557258035663055c1e1a4420",
  "parent_v86_manifest": "c177b41b77eca4adbdad0be51ce1aeee60d5fa11a3d89ab34dc2a727a77a9392",
  "rows": {
    "robust_frontier": 3,
    "exchange_history": 9,
    "adversarial_scenarios": 13,
    "parent_replay": 2
  },
  "status_counts": {
    "exchange_improved": 1
  },
  "max_replay_error": 1.0408340855860843e-16,
  "max_oracle_gap": 1.7029505507137888e-08,
  "min_gain_margin": 0.014208772569352088,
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
Q  target_channel  error  strategy     
0  0               0.01   gain_repaired    0.066169
                          minimax          0.040624
                          robust           0.041188

## Independent physical checks
{
  "rows": 2,
  "max_physical_error": 5.557189464528193e-12,
  "max_absolute_leakage_error": 6.248379938456061e-11,
  "max_slice_gain_scaled_error": 2.3751907940474727e-13,
  "scope": "synthetic target 0 at 1 percent; nominal and adversarial witness"
}
