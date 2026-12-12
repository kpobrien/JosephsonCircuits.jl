# Numerical references

These references describe the numerical methods used or adapted in the
package. The implementation notes and tests define the package-specific
choices; a reference to an algorithm does not imply that every detail of
its published implementation is used unchanged.

## Harmonic balance and circuit models

The [home-page bibliography](index.md#References) lists the circuit and
harmonic-balance texts and the published device comparisons.

## Nonlinear and linear solvers

- S. C. Eisenstat and H. F. Walker, “Choosing the Forcing Terms in an
  Inexact Newton Method,” *SIAM Journal on Scientific Computing* 17(1),
  16–32 (1996). [DOI](https://doi.org/10.1137/0917003),
  [authors' technical report](https://softlib.rice.edu/pub/CRPC-TRs/reports/CRPC-TR94463.pdf).
- Y. Saad and M. H. Schultz, “GMRES: A Generalized Minimal Residual
  Algorithm for Solving Nonsymmetric Linear Systems,” *SIAM Journal on
  Scientific and Statistical Computing* 7(3), 856–869 (1986).
  [DOI](https://doi.org/10.1137/0907058).
- J. Nocedal and S. J. Wright, *Numerical Optimization*, 2nd ed.
  (Springer, 2006), chapter 3, section 5.
- P. Deuflhard, *Newton Methods for Nonlinear Problems: Affine Invariance
  and Adaptive Algorithms* (Springer, 2004).

These cover the forcing terms by which Newton–Krylov sets the accuracy of
each linear solve, the GMRES that solves it, the interpolating steps of
`Backtracking()`, and the model of the residual along an inexact Newton
step its first backtrack follows.

## Stability

W.-J. Beyn, “An Integral Method for Solving Nonlinear Eigenvalue
Problems,” *Linear Algebra and its Applications* 436(10), 3839–3863
(2012). [DOI](https://doi.org/10.1016/j.laa.2011.03.030).

`ContourIntegral` reduces the moments of the inverse of the perturbation
operator around its circle to the poles inside, as in this paper; see the
[stability guide](stability.md).

H.-Y. Fan, W.-W. Lin, and P. Van Dooren, “Normwise Scaling of Second
Order Polynomial Matrices,” *SIAM Journal on Matrix Analysis and
Applications* 26(1), 252–256 (2004). The polynomial eigenproblem of the
polynomial methods is scaled as in this paper.

## Quantum noise

The noise conventions, symmetrized noise in quanta with the vacuum at half
a photon, and the quantum limit of a phase-preserving amplifier, half a
photon of added noise referred to its input, follow

- C. M. Caves, “Quantum Limits on Noise in Linear Amplifiers,” *Physical
  Review D* 26(8), 1817–1839 (1982).
  [DOI](https://doi.org/10.1103/PhysRevD.26.1817).
- A. A. Clerk, M. H. Devoret, S. M. Girvin, F. Marquardt, and
  R. J. Schoelkopf, “Introduction to Quantum Noise, Measurement, and
  Amplification,” *Reviews of Modern Physics* 82(2), 1155–1208 (2010).
  [DOI](https://doi.org/10.1103/RevModPhys.82.1155),
  [arXiv](https://arxiv.org/abs/0810.4729).

The noise a passive network emits in equilibrium, `(nbar + 1/2)(I - S*S')`,
the noise of a passive block and of `calcCnoise`, is Bosma's theorem:
H. Bosma, *On the Theory of Linear Noisy Systems*, Ph.D. thesis,
Technische Hogeschool Eindhoven (1967).

## Lobatto collocation

E. Hairer and G. Wanner, *Solving Ordinary Differential Equations II:
Stiff and Differential-Algebraic Problems*, 2nd ed., Springer (1996),
Sections IV.5 and IV.8, derives the Lobatto IIIA methods as collocation,
their stiff accuracy and A-stability with the diagonal Padé approximant
as stability function, and the transformation of the stage system by
the eigenvalues of the inverse tableau, here one complex pair. These results concern the underlying integration method;
history interpolation requires its own analysis.

## Rational fitting

- B. Gustavsen and A. Semlyen, “Rational Approximation of Frequency Domain
  Responses by Vector Fitting,” *IEEE Transactions on Power Delivery*
  14(3), 1052–1061 (1999).
  [Paper](https://www.sintef.no/globalassets/project/vectfit/vf_paper.pdf).
- B. Gustavsen, “Improving the Pole Relocating Properties of Vector
  Fitting,” *IEEE Transactions on Power Delivery* 21(3), 1587–1592 (2006).
  [Paper](https://www.sintef.no/globalassets/project/vectfit/relaxed_vf_paper.pdf).
- D. Deschrijver, M. Mrozowski, T. Dhaene, and D. De Zutter,
  “Macromodeling of Multiport Systems Using a Fast Implementation of the
  Vector Fitting Method,” *IEEE Microwave and Wireless Components Letters*
  18(6), 383–385 (2008).
  [Paper](https://www.sintef.no/globalassets/project/vectfit/fast_vf_paper.pdf).
- B. Gustavsen, “An Efficient Residue Perturbation Scheme for Passivity
  Enforcement of S-Parameter Rational Models,” *IEEE Transactions on
  Electromagnetic Compatibility* 67(3), 913–920 (2025).
  [Paper](https://doi.org/10.1109/TEMC.2025.3564403).
- C. Eckart and G. Young, “The Approximation of One Matrix by Another of
  Lower Rank,” *Psychometrika* 1(3), 211–218 (1936).
  [Paper](https://doi.org/10.1007/BF02288367).
- J. R. Rice and K. H. Usow, “The Lawson Algorithm and Extensions,”
  *Mathematics of Computation* 22(101), 118–127 (1968).
  [Paper](https://doi.org/10.1090/S0025-5718-1968-0232137-6).
- N. Halko, P.-G. Martinsson, and J. A. Tropp, “Finding Structure with
  Randomness: Probabilistic Algorithms for Constructing Approximate Matrix
  Decompositions,” *SIAM Review* 53(2), 217–288 (2011).
- C. L. Lawson and R. J. Hanson, *Solving Least Squares Problems*
  (Prentice-Hall, 1974).

These cover the relocation of common poles, the relaxed normalization,
the per-entry reduction that accelerates a multiport fit, and the
perturbation of the residues that enforces passivity. The last two serve
the order search: a fit of `N` poles is no closer to the samples than
their best approximation of rank `N + 1` (Eckart and Young), so an order
whose bound exceeds the tolerance is not fitted, and Lawson's reweighted
least squares bounds from below the error of every fit with given poles
(Rice and Usow), so an order whose poles cannot meet the tolerance is not
made passive.

## Transfer-matrix norms

S. Boyd and V. Balakrishnan, “A Regularity Result for the Singular Values
of a Transfer Matrix and a Quadratically Convergent Algorithm for Computing
its L-infinity-norm,” *Systems & Control Letters* 15(1), 1–7 (1990).
[Author's page and paper](https://web.stanford.edu/~boyd/papers/sv_of_tf.html).

The package finds the frequencies where a singular value of a rational
realization crosses a level from the Hamiltonian matrix or a pencil, as
in this paper, to validate a realization supplied directly at its
tolerance. See
[`passivityassessment`](@ref JosephsonCircuits.passivityassessment) for interpreting its verdicts.

## Traveling-wave line models

H. W. Dommel, “Digital Computer Solution of Electromagnetic Transients in
Single- and Multiphase Networks,” *IEEE Transactions on Power Apparatus
and Systems* PAS-88(4), 388–399 (1969).
[DOI](https://doi.org/10.1109/TPAS.1969.292459).

This is a historical circuit-transient reference for transmission-line
models based on traveling-wave delay relations. The package's centered
history interpolation, collocation stages, and discrete adjoint are described
separately in the [transient theory](transienttheory.md#Transmission-lines).
