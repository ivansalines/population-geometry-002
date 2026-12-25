# v98 Geodesic holonomy and transverse release

4 of 4 banks passed local checks. The analytic coefficients predict transverse speed T1 h and the path difference C2 h² + C3 h³.

~~~
   Q    z  target_delta        T1       C2  C3_regular   C3_hard  C3_speed         C3    C3_pace  C3_bend  stencil_pass  window_pass  bend_windows           status
 216 10.0         0.006 20.202530 4.629513    2.566394 38.439927 64.847272 105.853593 101.436192 4.417401             6            4             4 consistent_local
 216 14.0         0.006 20.919146 4.562500    2.411433 35.634950 56.906448  94.952830  89.622077 5.330753             6            4             4 consistent_local
1269 14.0         0.006 13.612817 9.757129    7.833856 43.924805 82.098738 133.857399 131.993262 1.864137             6            4             3 consistent_local
1269 14.0         0.009 13.574096 9.663430    7.769700 43.399663 81.174490 132.343853 130.515084 1.828769             6            4             3 consistent_local
~~~

The bending contribution is separately resolved when at least two windows pass the stricter bend test. Check bend_windows even when status is consistent_local.

Q216 z10.0 delta 0.006 at h=0.01 gives transverse speed 0.261321, path difference 0.0006042637, residual before cubic correction 0.00014131 and after 3.5459e-05.

Q216 z14.0 delta 0.006 at h=0.01 gives transverse speed 0.2650524, path difference 0.0005800151, residual before cubic correction 0.00012377 and after 2.8812e-05.

Q1269 z14.0 delta 0.006 at h=0.01 gives transverse speed 0.1480853, path difference 0.001121045, residual before cubic correction 0.00014533 and after 1.1475e-05.

Q1269 z14.0 delta 0.009 at h=0.01 gives transverse speed 0.1476685, path difference 0.001110016, residual before cubic correction 0.00014367 and after 1.1329e-05.

Static derivatives per gain fraction at fixed radius. Local simple branches only.
The loop follows shortest geodesic segments. Curved branch paths would define a different loop.
Finite precision and overlapping windows. Post-cubic slopes are descriptive only.

## Independent checks
{
  "rows": 48,
  "max_physical_error": 1.118813836670431e-10,
  "max_absolute_leakage_error": 7.966938220249631e-11,
  "max_signed_slice_scaled_error": 1.9864946926974193e-09,
  "radii": [
    0.0592649167776107,
    0.0621983069181442,
    0.0758403080701828,
    0.0759002202749252
  ],
  "scope": "nominal and perturbed fields for hard aligned and regular witnesses at +.0002, +.001 and +.005; all six signed slices"
}
