# V58 results

  Q     case  axial_face  kappa_discrete  kappa_fitted  incoming_face_amplitude     rayleigh     residual  sign_reliable
216     base   20.050125        0.359139      0.356914                 0.001562 1.788462e-05 2.508997e-17           True
216  add50_N   25.062657        0.359146      0.358781                 0.000258 4.875527e-07 2.503238e-17           True
216 extend10   30.075188        0.359146      0.359086                 0.000043 1.331183e-08 2.493152e-17           True

## Fits
  Q boundary       dZ            fit  n     slope  intercept  log_rms   loo_min   loo_max
216        N 0.100251      comm_vs_L  3 -0.358706   2.360209 0.000737 -0.359018 -0.358394
216        N 0.100251      tail_vs_L  3 -0.359008   0.736476 0.000221 -0.359102 -0.358915
216        N 0.100251    lambda_vs_L  3 -0.718504   3.474258 0.000366 -0.718659 -0.718349
216        N 0.100251 lambda_vs_comm  3  2.003041  -1.253343 0.001842  2.000870  2.005217
216        N 0.100251 lambda_vs_tail  3  2.001355   2.000308 0.000808  2.000403  2.002308

## Limitations
- Finite radial domain and axial cell discretization; vacuum edge is the axial infinite-domain threshold at fixed radial discretization, not a full continuum certificate.
- Odd residual inclusion is local; sign-reliable threshold is ten times the residual, not an exact eigenvalue bound on a globally tracked branch.
- Mixed precision defect correction, not arbitrary precision.
- Core-restricted spectral comparison does not imply full-domain eigenvector equivalence; local Ritz coverage is diagnostic, not inertia certification.
- Fixed spectral windows are chosen from v57; window-rank changes and small restriction singular values must be reported.
- No physical-time dynamics or infinite-time exhaustion inference.
