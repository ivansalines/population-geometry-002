# v97 Relative angular transport

4 of 4 banks passed the local criteria. Signed shares use squared relative speed as denominator. Angles compare witness tangents at release.

~~~
   Q    z  target_delta  tangent_angle_deg  regular_share  hard_share  cross_share  K_fixed  K_moving  stencil_pass           status
 216 10.0         0.006         101.948434       0.529291    0.304484     0.166225 0.865527  0.458116             6 consistent_local
 216 14.0         0.006         103.005024       0.431578    0.384969     0.183453 1.415579  0.610932             6 consistent_local
1269 14.0         0.006          96.680204       0.191943    0.721478     0.086579 1.538020  0.295212             6 consistent_local
1269 14.0         0.009          96.580396       0.193031    0.721439     0.085530 1.542508  0.297752             6 consistent_local
~~~

Q216 z10.0 delta 0.006 at h=0.01 gives opening 3.61474, transverse 0.261321 and speed 3.624173 rad per gain. Maximum opening discrepancy 7.81e-11.

Q216 z14.0 delta 0.006 at h=0.01 gives opening 3.443397, transverse 0.2650524 and speed 3.453583 rad per gain. Maximum opening discrepancy 1.94e-10.

Q1269 z14.0 delta 0.006 at h=0.01 gives opening 4.192231, transverse 0.1480853 and speed 4.194845 rad per gain. Maximum opening discrepancy 5.59e-11.

Q1269 z14.0 delta 0.009 at h=0.01 gives opening 4.173551, transverse 0.1476685 and speed 4.176163 rad per gain. Maximum opening discrepancy 2.02e-10.

Unit-sphere transport along the shortest great-circle arc. Velocity is per unit gain, with radius fixed.
Selected local branches, float64 and finite differences. Dynamics, uniqueness and global optimality remain open.
Coordinate shares depend on basis. The zero-cross value is a comparison at fixed speeds.

## Independent checks
{
  "rows": 48,
  "max_physical_error": 1.1188236648408301e-10,
  "max_absolute_leakage_error": 7.8069439801709e-11,
  "max_signed_slice_scaled_error": 1.974061813588442e-09,
  "radii": [
    0.0592649167776107,
    0.0621983069181442,
    0.0758403080701828,
    0.0759002202749252
  ],
  "scope": "nominal and perturbed fields for hard aligned and regular witnesses at +.0001, +.0005 and +.002; all six signed slices"
}
