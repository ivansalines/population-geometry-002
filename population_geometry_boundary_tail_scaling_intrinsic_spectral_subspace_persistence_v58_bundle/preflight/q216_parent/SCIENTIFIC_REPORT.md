# V58 results

  Q     case  axial_face  kappa_discrete  kappa_fitted  incoming_face_amplitude     rayleigh     residual  sign_reliable
216     base   20.050125        0.359139      0.356914                 0.001562 1.788462e-05 4.286483e-13           True
216 extend10   30.075188        0.359146      0.359086                 0.000043 1.331183e-08 4.396399e-13           True
216 extend20   40.100251        0.359146      0.359144                 0.000001 9.928648e-12 4.249331e-13           True

## Fits
  Q boundary       dZ            fit  n     slope  intercept  log_rms   loo_min   loo_max
216        N 0.100251      comm_vs_L  3 -0.358920   2.364694 0.001011 -0.359134 -0.358706
216        N 0.100251      tail_vs_L  3 -0.359075   0.737877 0.000315 -0.359142 -0.359008
216        N 0.100251    lambda_vs_L  3 -0.718401   3.472115 0.000485 -0.718504 -0.718298
216        N 0.100251 lambda_vs_comm  3  2.001561  -1.260968 0.002510  2.000083  2.003042
216        N 0.100251 lambda_vs_tail  3  2.000698   1.995846 0.001115  2.000042  2.001355

## Limitations
- Finite radial domain and axial cell discretization; vacuum edge is the axial infinite-domain threshold at fixed radial discretization, not a full continuum certificate.
- Odd residual inclusion is local; sign-reliable threshold is ten times the residual, not an exact eigenvalue bound on a globally tracked branch.
- Mixed precision defect correction, not arbitrary precision.
- Core-restricted spectral comparison does not imply full-domain eigenvector equivalence; local Ritz coverage is diagnostic, not inertia certification.
- Fixed spectral windows are chosen from v57; window-rank changes and small restriction singular values must be reported.
- No physical-time dynamics or infinite-time exhaustion inference.
