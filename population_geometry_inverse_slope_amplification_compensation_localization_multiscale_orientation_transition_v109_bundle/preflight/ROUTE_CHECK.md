# Independent route check on the v108 knot table

The preflight identifies stride 6 as an informative intermediate step. This additional check repeats the crossing solves on the original v108 gain table with the denser blend scans used on the server. It also recomputes 24 endpoint rows in a temporary directory to test the cache and reloads them once. These smoke-test rows do not enter the comparisons. The output is route_check.log. For the half-step test the physical sampling offsets are exactly those specified for the server. The fixed-offset check in this auxiliary script uses a single archived tick (1/256000) and is excluded from these tables.

|Stride 6, half step|Residual cosine|Shift cosine|Shift without DE|DE shift share|First exponent|
|---|---:|---:|---:|---:|---:|
|Cubic|+0.794857|−0.268488|+0.848431|67.06%|0.699005|
|PCHIP|+0.437767|−0.449201|+0.693993|73.95%|0.461298|
|Direct|−0.990491|−0.996906|−0.993419|53.17%|None detected|

Cubic and PCHIP show a change of sign between the two metrics and again after dropping DE from the shift cosine. On the direct route the alignment is negative throughout the sampled weighting path. The effect therefore depends on the transport calculation. The samples share their underlying model. The observed sign changes do not establish an intrinsic transition.
