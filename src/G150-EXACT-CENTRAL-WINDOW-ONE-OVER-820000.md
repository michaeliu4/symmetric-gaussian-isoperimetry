# G150. An effective small-pressure theorem and explicit central phase

Fix Gaussian probability normalization throughout. Write \(I_N\) for the origin-symmetric isoperimetric profile in prescribed dimension N, \(I_\infty=\inf_N I_N\), \(m=1/2+\Delta\), \(j_n=\rho_n\circ F_n^{-1}\) for the radial chi profiles, \(c=1/\sqrt\pi\). For lower masses take complements. Under the inputs below one has the following results:

* At every positive off-half mass where an actual dimension-free attainer has pressure \(0<b\le.001\) (outward \(H-u=-b\) for the larger side), that attainer is a centered ball in a winning rank times free Gaussian directions, up to null sets and rotation. Here and below a rank-one essential attainer uses the established one-dimensional classification; the pressure argument itself applies to smooth compact convex essential cores of rank at least two. **No assumption of a maximizing hazard knot is needed.**
* Let \(\Delta_0=1/820000,\ N_0=298844444445\). For \(0<\Delta\le\Delta_0\), \(I_\infty(m)=\min_{n\ge1}j_n(m)\) with the above classification. At half \(I_\infty=c\) with no finite attainer by B053.
* For every prescribed \(N\ge N_0\), \(I_N(m)=\min_{1\le n\le N}j_n(m)\) on \(0\le\Delta\le\Delta_0\). Also \(I_N(m)=I_\infty(m)\) whenever \(\Delta\ge\Delta_0,\ m<1\), **not** an assertion that \(I_\infty\) is known in the remaining intermediate gap.

These statements enlarge G133; they do not resolve all dimensions or all masses.

### 1. Pressure dual and all-angle rigidity

At an actual off-half dimension-free attainer, G029 and the reduction for padded minimizers give a smooth compact convex essential core. Rank one cannot have \(b\le.001\) in the larger-side orientation: a centered interval has radius at least the median, and its complement has the wrong pressure sign. In higher ranks use G145 with \(0<b\le.001\): the first variation is a supporting slope of the concave profile, whose value at half is c, and ordinary stability holds in the effective dimension. In particular \(P=I_\infty(m)\ge c-b\Delta\). Alternatively the following lower comparison is valid on any prescribed minimizing core satisfying those same G145 hypotheses with its own profile.

For \(j\ge1\) let \(R_j-j/R_j=b\) with \(R_j>0\), and define
\[
 C_j(b)=\rho_{j+1}(R_j)+b(F_{j+1}(R_j)-1/2),\qquad
 C=\inf_{j\ge1} C_j(b).
\]
By differentiation, \(C_j(b)=\max_r[\rho_{j+1}(r)+b(F_{j+1}(r)-1/2)]\); the maximum at \(R_j\) is unique. Evaluation at the median gives \(C_j\ge c\) by B053. At fixed b, \(R_j-\sqrt j\to b/2\), and the usual chi local limit gives
\[
 C\le\lim_j C_j=c e^{-b^2/4}+b[\Phi(b/\sqrt2)-1/2]\le c+(c/2)b^2<c+.3b^2.
\]
For instance the density convergence follows from the mode limit in G122 and
\(j\log(1+y/\sqrt j)-y\sqrt j-y^2/2\to-y^2\); CDF convergence follows by domination by a constant times \(e^{-y^2/2}\) since the log-density has second derivative \(\le-1\). Take these C and \(\gamma=b\) in G148. At the integer nodes \(z=j^{-1/2}\), \(S(z)=\sqrt j/R_j\); translating the radius in the normal integral gives the exact identity
\[
 Z_z=Y_z(S(z))=\frac{C-b(F_{j+1}(R_j)-1/2)}{\rho_{j+1}(R_j)}\le1.
\]
Hence G147–149, using G146, give \(E Y\le1\), strictly unless the core is round.

The exterior normal formula is exact for a convex body. Integrating inward through the first focal time with the product of clipped factors gives an upper bound by nearest-point coverage, using the area formula and ignoring a null cut locus. Since both weights \(C\pm b/2\) are positive, this yields
\[
                 1\ge EY\ge \frac{C-b\Delta}{P}.
\]
Thus \(P+b\Delta\ge C\), with equality only at a centered sphere. For a dimension-free winner \(P\le j_{j+1}(m)\) for every j, so \(P+b\Delta\le C\) too. This proves the pressure theorem. **For a prescribed winner alone the second inequality is not automatic**, since the minimizing intercept rank might exceed the prescribed dimension.

### 2. Mass and dimension transfer

G128 proves \(b\le820\Delta\) a.e. on \(0<\Delta<9\cdot10^{-6}\); by concavity this holds for every supporting pressure at each interior point by approaching from the right. Thus \(b\le.001\) throughout the stated punctured interval. G029 supplies actual finite-dimensional winners there; alternatively equality of the values follows first a.e. and then by continuity, and the earlier arguments classify each finite attainer. At \(\Delta_0\) the pressure is at least \(3\Delta_0\) by T120. At all larger masses it remains at least that by concavity. R27 gives \(n+1\le4/b^2\) on every such convex essential winner of rank \(n\ge2\), so \(n\le4/(9\Delta_0^2)-1<N_0\). Rank one is already smaller. Padding a dimension-free winner proves \(I_N=I_\infty\) on this part as claimed.

For fixed \(N\ge N_0\), R6 orders the adjacent crossings with every rank present. At \(1/2+\Delta_0\) a winning rank is strictly below N. Hence \(1/2<\tau_{N,N+1}<1/2+\Delta_0\), and between this crossing and the upper endpoint a dimension-free winning rank can be chosen \(\le N\). At the crossing the N-ball itself wins. B038's ordinary width-to-hazard propagation now gives the N-ball value all the way to half; R6 identifies this with the restricted-rank minimum throughout. This is a value assertion and does not itself classify all prescribed winners where their value exceeds \(I_\infty\).

### 3. Dependency and scalar replay map

* Profile and geometric reduction: B038, B053, G029, R6, R27, T120, G128; normal sign/coverage as V46 and G133. No allowance for an arbitrary prescribed minimizer to gain a free dimension.
* Curvature and regression: G145 uses T124–126, T129 §4 (profile chord rather than a paired maximizer), T131/T134–135 exterior kernels, S80 and V95–96. G146 adds V88's inverse estimate and V95's centered angular test. G147 uses V93's weighted Gauss estimate and V94 with V105's clipped derivative correction. Its own derivative vanishes above 3.4, before clipping occurs.
* G148 uses V91's angular Legendre supersolutions (including the j=2 ODE's linear interpolation in the squared real node parameter), R116's nodal comparison and V97's real-angle price only through \(x=.1\). V91's radial estimate is replaced by G148 §3.
* G149 uses the R160–166 double contact, divided difference and interpolated price (V97 §3), with the bounds of R182/R180 for \(x\le.012,\ \gamma=b,\ c\le C\le c+.3b^2\). All required nodal heights are supplied above at the very same C. Neither a maximizing pair, a selected angle interval nor a nontrivial estimate on the height deficit is assumed.
* Exact small univariate sign replays for G147 §2 and G148 §3: **geometry-G148-replay** (Python source, SymPy and NumPy object integers), **geometry-G148-output** (positive minima as decimals; sign tests are on the numerator before division). The full polynomial definitions and coefficient transforms are in the proofs. G149 requires no further code.