# v97 Relative angular transport

1 of 1 banks passed the local criteria. Signed shares use squared relative speed as denominator. Angles compare witness tangents at release.

~~~
 Q    z  target_delta  tangent_angle_deg  regular_share  hard_share  cross_share  K_fixed  K_moving  stencil_pass           status
 0 10.0         0.036          89.218048       0.002144    0.999119    -0.001263 6.692398   0.01435             6 consistent_local
~~~

Q0 z10.0 delta 0.036 at h=0.01 gives opening 27.33088, transverse 0.5209173 and speed 27.33584 rad per gain. Maximum opening discrepancy 2.17e-10.

Unit-sphere transport along the shortest great-circle arc. Velocity is per unit gain, with radius fixed.
Selected local branches, float64 and finite differences. Dynamics, uniqueness and global optimality remain open.
Coordinate shares depend on basis. The zero-cross value is a comparison at fixed speeds.

## Independent checks
{
  "rows": 12,
  "max_physical_error": 2.0753529280935697e-10,
  "max_absolute_leakage_error": 1.0002193517877345e-11,
  "max_signed_slice_scaled_error": 1.4043965161590253e-11,
  "radii": [
    0.0946905320882797
  ],
  "scope": "nominal and perturbed fields for hard aligned and regular witnesses at +.0001, +.0005 and +.002; all six signed slices"
}
