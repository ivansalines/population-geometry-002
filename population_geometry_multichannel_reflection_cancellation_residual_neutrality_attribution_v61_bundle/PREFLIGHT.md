# Local preflight: selected actual full-grid calculations

All archived logs show authentication of the 213 V58 files and 10 files each of V59 and V60. All selected branches reached the stationary force target; the final script's self-test passed. These are selected runs, not the complete scan. The base216, base1269 and mid snapshots were generated before adding self-consistent matching and final scaling output; actual includes the first self-consistent implementation; final_branches exercises the final script with isolated, cumulative and +/- probes. The full command arguments are in the archived run_report.json files. Only the first eight radial-channel rows per branch are retained in these preflight snapshots; complete radial_channels.csv is produced by every server run. No NPZ arrays are stored here.

## Findings
- Q1269 base: scalar +1.48254826e-11; single1 -6.33515952e-13; all -8.48809995e-13; all_actual -8.48886142e-13.
- Q216 base: scalar -1.51754656e-8; single1 -2.03021992e-8; all -2.03339970e-8; all_actual -2.05153980e-8.
- At add50_N, Q216 all -9.22366424e-11 is resolved; the slope between this and base versus the fitted fundamental amplitude is 3.00635. This is a two-point slope, not a confirmed asymptotic law.
- At add50_N, Q1269 all -1.79172801e-16 is below the ten-residual threshold (residual 2.76e-17). It must not be used in a resolved residual power fit. Its sign is not claimed.
- Q1269 base all_actual retains a negative residual even with all linear channels matched at the new multiplier. Q216 likewise. The linear vacuum map is not an exact nonlinear transparent boundary, so this is not evidence of broken intrinsic translational invariance in the infinite domain.
- Q1269 base all: sequential response/frozen ratio 0.999856; Q216 base all 0.995059. The equipartition is approximate, not an analytical identity.

## Reproduction
Use README commands, replacing --q, --cases, --branches and --out-dir with the arguments in each run_report. New final script adds matching_iterations and residual_scaling.csv, so older snapshot schemas are subsets. first8_radial_channels.csv uses the radial_channels.csv dictionary and channel < 8 filter. Full scan and all checkpoint preservation remain server tasks.
