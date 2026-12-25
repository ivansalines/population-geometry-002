# Preflight
- v83 sendback, source and output SHA-256 manifests checked; parent v83 output manifest pinned. Actual v83 parent code retained, no real physical run locally.
- Synthetic QR direct norm test and two-position cancellation test passed. 594 frontier points, 36 independent combined-source solves, max physical residual 2.323e-10, max parent replay 1.378e-14, max bank-scaled direct error 6.432e-11.
- Raw optimization showed nonmonotone sampled candidates; retained feasible higher-threshold/single-source directions explicitly, final sampled envelope zero violations above 1e-8. 233 bound_loose, 27 single_fallback, 7 higher_threshold_fallback, 327 numerically_resolved. No global optimum certification.
- CSV dictionary and synthetic key uniqueness checked. Python and board JS syntax checked, no visual browser test.
- Real 400-mode bank and independent solves not executed locally.
