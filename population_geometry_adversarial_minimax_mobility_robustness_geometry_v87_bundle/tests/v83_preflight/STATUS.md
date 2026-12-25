# Preflight status
- Parent v82 source, output and sendback SHA-256 manifests checked against the uploaded archive; archived and external log bytes equal.
- Analytic rank-one, trust-region hard-case and 20 dense-grid comparisons passed.
- Synthetic subset: 594 frontier points; 36 independently re-solved combinations; physical residual and visible-vector comparison passed. Near-null ratios require conditioning caution.
- Real v82 Gram subset: 2,376 frontier points, 72 target configurations, no new real physical solve. No sampled monotonicity violations above 1e-8.
- Full real scan and physical replay: not executed locally. Run on server.
- Standalone board generated from real subset; JavaScript syntax checked; no graphical browser test.
