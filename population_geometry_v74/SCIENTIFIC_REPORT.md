# V74 Oriented opening–closure balance

{
  "classification": "FINITE_RADIAL_FROZEN_TRACE_ORIENTED_ROOT_BALANCE_DIAGNOSTIC_ONLY",
  "arguments": {
    "parent": "population_geometry_v58",
    "parent_v72": "population_geometry_v72",
    "parent_v73": "population_geometry_v73",
    "out_dir": "population_geometry_v74",
    "q": [
      216,
      1269
    ],
    "cases": [
      "close90",
      "base"
    ],
    "self_test": false,
    "synthetic_output": null
  },
  "parent_v73": "d93d83d12b12d582e75ba23d3adc5f65d7a4484c6913ee61400411ec64efff61",
  "parent_v72": "2c98d3dd5aac5c044afc971ab9f0b3809e90b46a48315e89283f71677f060eb4",
  "rows": {
    "folds": 4,
    "design": 128,
    "source_coefficients": 2304,
    "coordinate_jets": 32,
    "roots": 256,
    "separation": 109,
    "sensitivity": 8,
    "scaling_fits": 20
  },
  "environment": {
    "python": "3.13.18",
    "numpy": "2.4.1",
    "scipy": "1.17.1"
  },
  "limitations": [
    "Finite radial and axial h/4 shell; fixed trace/multiplier.",
    "Source-space interventions, not a nonlinear modification of the equilibrium.",
    "Physical signed square-root coordinate ignores finite fold linear residual in the analytic chart.",
    "Numerical brackets and heuristic uncertainty, not interval certificates.",
    "Balanced exponent conditional on nonzero seventh coefficient and resolved lower-order residuals."
  ]
}

## Scaling
   Q   group   experiment          variant  resolved_pairs  relative_exponent  expected_exponent
 216 close90 frozen_trace           native               3           0.462444                0.5
 216 close90 frozen_trace         balanced               2                NaN                1.5
 216 close90 frozen_trace balanced_visible               2                NaN                1.5
 216 close90 frozen_trace         negative               3           0.711878                0.5
 216 close90 frozen_trace         positive               3           0.470807                0.5
 216    base frozen_trace           native               4           0.494250                0.5
 216    base frozen_trace         balanced               2                NaN                1.5
 216    base frozen_trace balanced_visible               2                NaN                1.5
 216    base frozen_trace         negative               3           0.852625                0.5
 216    base frozen_trace         positive               3           0.494835                0.5
1269 close90 frozen_trace           native               5           0.495630                0.5
1269 close90 frozen_trace         balanced               3           1.538185                1.5
1269 close90 frozen_trace balanced_visible               3           1.485735                1.5
1269 close90 frozen_trace         negative               4           0.542529                0.5
1269 close90 frozen_trace         positive               4           0.503742                0.5
1269    base frozen_trace           native               5           0.495336                0.5
1269    base frozen_trace         balanced               3           1.521363                1.5
1269    base frozen_trace balanced_visible               3           1.497980                1.5
1269    base frozen_trace         negative               4           0.525660                0.5
1269    base frozen_trace         positive               4           0.501742                0.5

## Root sensitivity
   Q   group   experiment  branch  delta0  implicit  finite_difference  absolute_error  relative_error  fd_uncertainty_proxy  fd_resolved
 216 close90 frozen_trace      -1   0.036  0.001331           0.001331    7.607429e-09        0.000006              0.000026         True
 216 close90 frozen_trace       1   0.036 -0.002849          -0.002851    1.314067e-06        0.000461              0.000027         True
 216    base frozen_trace      -1   0.036  0.002808           0.002808    4.347544e-07        0.000155              0.000138         True
 216    base frozen_trace       1   0.036 -0.006660          -0.006674    1.447383e-05        0.002169              0.000143         True
1269 close90 frozen_trace      -1   0.036  0.002715           0.002715    6.290574e-07        0.000232              0.000003         True
1269 close90 frozen_trace       1   0.036 -0.004384          -0.004387    3.548179e-06        0.000809              0.000003         True
1269    base frozen_trace      -1   0.036  0.002733           0.002734    7.059212e-07        0.000258              0.000004         True
1269    base frozen_trace       1   0.036 -0.004101          -0.004104    2.882865e-06        0.000703              0.000004         True
