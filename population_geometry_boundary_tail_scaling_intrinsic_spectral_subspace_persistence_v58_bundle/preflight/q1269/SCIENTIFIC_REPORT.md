# V58 results

   Q     case  axial_face  kappa_discrete  kappa_fitted  incoming_face_amplitude     rayleigh     residual  sign_reliable
1269     base   20.050125        0.561437      0.561284             4.272516e-05 2.642170e-08 2.716772e-17           True
1269 extend10   30.075188        0.561437      0.561436             1.535958e-07 3.393792e-13 2.726311e-17           True

## Fits
   Q boundary       dZ            fit  n     slope  intercept      log_rms  loo_min  loo_max
1269        N 0.100251      comm_vs_L  2 -0.561764   3.403049 3.972055e-15      NaN      NaN
1269        N 0.100251      tail_vs_L  2 -0.561415   1.195715 3.996803e-15      NaN      NaN
1269        N 0.100251    lambda_vs_L  2 -1.123442   5.076076 1.123467e-14      NaN      NaN
1269        N 0.100251 lambda_vs_comm  2  1.999848  -1.729506 1.741034e-14      NaN      NaN
1269        N 0.100251 lambda_vs_tail  2  2.001091   2.683341 3.580362e-15      NaN      NaN

## Limitations
- Finite radial domain and axial cell discretization; vacuum edge is the axial infinite-domain threshold at fixed radial discretization, not a full continuum certificate.
- Odd residual inclusion is local; sign-reliable threshold is ten times the residual, not an exact eigenvalue bound on a globally tracked branch.
- Mixed precision defect correction, not arbitrary precision.
- Core-restricted spectral comparison does not imply full-domain eigenvector equivalence; local Ritz coverage is diagnostic, not inertia certification.
- Fixed spectral windows are chosen from v57; window-rank changes and small restriction singular values must be reported.
- No physical-time dynamics or infinite-time exhaustion inference.
