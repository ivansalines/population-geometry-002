# v98 Geodesic holonomy and transverse release

1 of 1 banks passed local checks. The analytic coefficients predict transverse speed T1 h and the path difference C2 h² + C3 h³.

~~~
 Q    z  target_delta        T1         C2  C3_regular     C3_hard    C3_speed          C3     C3_pace   C3_bend  stencil_pass  window_pass  bend_windows           status
 0 10.0         0.036 55.767822 256.205714   38.417915 2448.246909 4908.978453 7395.643277 7401.717521 -6.074244             6            4             3 consistent_local
~~~

The bending contribution is separately resolved when at least two windows pass the stricter bend test. Check bend_windows even when status is consistent_local.

Q0 z10.0 delta 0.036 at h=0.01 gives transverse speed 0.5209173, path difference 0.03496273, residual before cubic correction 0.0093422 and after 0.0019465.

Static derivatives per gain fraction at fixed radius. Local simple branches only.
The loop follows shortest geodesic segments. Curved branch paths would define a different loop.
Finite precision and overlapping windows. Post-cubic slopes are descriptive only.

## Independent checks
{
  "rows": 12,
  "max_physical_error": 2.0807297041495175e-10,
  "max_absolute_leakage_error": 1.02173547400497e-11,
  "max_signed_slice_scaled_error": 1.3990193199569317e-11,
  "radii": [
    0.0946905320882797
  ],
  "scope": "nominal and perturbed fields for hard aligned and regular witnesses at +.0002, +.001 and +.005; all six signed slices"
}
