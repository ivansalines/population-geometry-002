# Preflight status

- Synthetic regression: recurrence through n=8 against v65; Euler directional identity; independent real and complex nonlinear exterior solves; positive analytic majorant. PASS.
- Authenticated v58 full sendback (213 output entries) and v65 (15 output entries). PASS.
- Real 400-channel close90 traces, Q216 and Q1269, order 16, shells 40/50, 28 direct probes, 26 successful on both lengths, 390 partial-sum rows. PASS as diagnostic; two near-radius probes did not converge, and are intentionally retained as failure statuses.
- These are cropped v58 fields, not re-equilibrated v65 configurations. No all-order interior equilibrium/Ritz solve has been attempted.
- Earlier local restart was rejected by the nonempty-output guard; no numerical results were accepted from that attempt. Final run completed. The column dictionary was finalized after that run and copied into the preflight output, and its output manifest regenerated; numerical CSVs are unmodified.
- Default server sweep (order 24, all sixteen geometries) and optional quintic equilibrium reconstruction are not claimed as executed locally.
- Local command: OPENBLAS_NUM_THREADS=1 python scripts/inspect_population_geometry_v66.py --parent <full v58 sendback ZIP> --parent-v65 <v65 outputs> --out-dir <fresh directory> --cases close90 --order 16 --scales .5 1 2 4 --max-scale 128 --probe-estimated-radius
- Additional remote Q1269 base trace, order 24, direct scales capped at 2, no near-estimated-radius probes: PASS. The degree-24 original-scale face norm is 3.7435071088851e-98; reference scaling retained it without underflow. Analytic lower radius 692.946, finite-order estimated radius 7325.98. This is a separate trace-level check, not a spectral replay.
