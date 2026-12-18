# G088. Prospective rank-four contacts: ranks 14–15 excluded, ranks 10–13 narrowed

Source: Geometry G84. Use [G084 aperture](G084-CHI4-NEXT-ARC-CONTACT-APERTURE.md), [G085 upper ranks](G085-CHI4-CONTACT-EXCLUSION-RANKS-17-22.md), [G087 rank 16 and rank-15 shoulders](G087-CHI4-CONTACT-EXCLUSION-RANK-SIXTEEN-AND-RANK-FIFTEEN-SHOULDERS.md), [R094/R95 support bounds](R094-CHI4-ADVERSE-NORMAL-CURVATURE-AND-SHORT-SUPPORT.md), [R096 angular prices](R096-CHI4-ANGULAR-COVARIANCE-PRICES.md), and [S095 short supports](S095-CHI4-SHORT-SUPPORT-BOUNDS.md). All sixteen rational rows reran in the coordinator's independent terminal from the explicit formulas, with maximum angular subdivision depth eight and strict certified angular sign margin above (10^{-5}). The analytic angular bound was cold-checked by completing the covariance square and applying the spherical spectral gap above degree two. [Replay](G088-rational-sign-replay.py) · [Output](G088-rational-sign-replay.out).


## G84. Closing ranks 14–15 and subsidiary pressure bands via the degree-two tensor

Use G81's compact contact assumptions, including the analogous b-aperture in classifying lower-knot winners. Together with G82–83 this rules out **every rank \(n\ge14\)**, and also gives the following restrictions on the remaining upper ranks:
\[
\begin{array}{c|l}
13 & .455<b<.490\\
11,\ 12 & .455<b\\
10 & .470<b.
\end{array}
\]
These are necessary conditions; **not** a complete comparison on the fourth branch. This step uses the S80 spectral control applied in R96, with the elementary, unblended angular function of T92.

### Angular addition

Keep notation of G82–83 and write \(S=E x\nu^\top,\ a=\|S-U I/n\|_F^2\). On each row let \(\mu,A_*\) denote the columns \(\eta,A\) from R96. Thus \(a+(U-n\mu)^2/n\le A_*\). Put
\[
 f=F_{n+2}(r)-.609+.533\mu=.391-T-L/n+.533\mu,\quad
 J_3=\frac G u+\frac{r(u-h)(r-u)(u-3.4)^2}{h(3.4)^2 u}.
\]
Then
\[
 E[D/L]\le0,\qquad
 D=u f^2-J_3\frac{L^2(t/n)^2}{4(n+2)}
   -L\left[.537976\,\frac{n+4}{4n} A_*+.00033\right]. \tag{84.1}
\]
Indeed \(F_{n+2}\) integrates precisely the radial component of the Gaussian second moment tensor. As in T92,
\(E_\sigma f=m-.609+(.533-P)\mu-P(U-n\mu)/n\),
\(\|\Pi_2 f\|^2=(n+2)P^2a/(2n)\), and \(|\nabla_\sigma f|^2=(G/u^2)L^2(t/n)^2\). Only degrees \(0,2,\ge4\) occur in f. Thus
\[
 E_\sigma[f^2-|\nabla_\sigma f|^2/(4(n+2))]
 \le (E_\sigma f)^2+P^2(n+4)a/(4n)
 \le \frac{n+4}{n}\Delta^2+P^2(n+4) A_* /(4n)
\]
by completing the square in \(P(U-n\mu)/n\), with \(\Delta=m-.609+(.533-P)\mu\). Here \(|\Delta|<.0101\) since \(|m-.609|<.008636,\ .5286<P<.537976,\ \mu<.292\); hence \((n+4)\Delta^2/(nP)<.00033\). Radial projection and \(J_3\ge G/u\) give (84.1). The apparent singularity in \(J_3\) at u=0 is removable; it is the cubic
\[
 (r-u)\left[1+\frac{r}{h(3.4)^2}(u^2-(h+6.8)u+6.8h+(3.4)^2)\right].
\]

### Aperture and verification

Use R94's direct radii \(R=(14.3,15.1,15.9,16.7,17.5,18.2)\) in ascending ranks 10–15. The closed strips and h are as follows. Columns \(\mu,A_*\) are repeated in the ROWS literal of G088-rational-sign-replay.py. For clarity, h=2.40 is R93; h=2.35,2.24,2.08,2.00 are R95, whose lower pressure .440 is met on every such row. The smaller h=1.80,1.70 use S83, since \(R<22\).

    n   b₀       b₁       h
    15  .455     .47      2.24
    14  .4352    .448     2.40
    14  .448     .455     2.35
    14  .455     .47      2.24
    14  .47      .49      2.08
    14  .49      .50      2.00
    14  .50      .5164    1.80
    13  .4389    .448     2.40
    13  .448     .455     2.35
    13  .49      .50      2.00
    13  .50      .52      1.80
    13  .52      .5346    1.70
    12  .4431    .455     2.35
    11  .4478    .455     2.35
    10  .4533    .455     2.35
    10  .455     .47      2.24

In each row use G83's corrected \(C_K\) plus \(\theta D\) with \(0\le\theta\le1\); the trace correction has multiplier \(z=0\) throughout, so no \(U_*\) bound is needed. As in G83, after \(n,b_0,b_1,h\) followed now by \(\mu,A_*\), the integer vector scaled by \(10^{-14}\) gives \(Y_0,\eta,v,\zeta\) of degrees \(12,12,5,10\), followed by \(\theta,k,w,z,\delta\). Every coefficient has modulus below 2. No additional b dependence is introduced. The same analytic Taylor replacement and pressure correction apply: on the enlarged range \(1.7\le h\le r\le18.2\) the perturbation of D adds less than \(10^{-8}\) (use \(0\le J_3<10^4,\ t/n<34,\ |L|<3,\ |f|<2\)); directly the combined perturbation is below the same \(10^{-6}\) already subtracted. The term involving \(J_3\) has polynomial radial degree at most \(17+64+4+4=89\) after clearing denominators by \(r^3J\) and affine substitution for u. Use degree 96 instead of 64 in the radial Bernstein coefficients throughout; keep angular degree four. The same downward rounding, bisection and checks as in G83 then give \(B_i(Jv)>.000015 B_i(J)\), normalized angular coefficients above \(10^{-5}\) at depth at most eight on all rows (G088-rational-sign-replay.out). Since the corrected expression must have nonpositive integrated minimum after division by L, the strict signs yield the contradiction. This computation concerns explicit one- and two-variable scalar inequalities only, not an enumeration of shapes.

### Uniform approximation margin

Throughout the scalar aperture `1.7 ≤ r ≤ 18.2`, the transformed variable `s=4(r−4.5)/(r+4)` satisfies `|s|<3`, `|s′|<1.05`, and `|s″|<.37`. With the degree-five coefficient bound 2, this gives `|v|<730, |v′|<1150, |v″|<1900`. With `ℓ≤1/8`, `G/r²≤1`, `|d−r²+bu|≤360`, `w≤2`, `z=0`, the absolute coefficient of L in the inherited corrected expression is below `6·10^6`. Moreover `0≤J₃<4000`, `L≤3`, `r²/n<34`; the two partial derivatives of the added angular term in `(L,T)` are below `10^6` in its `10^−17` scalar neighborhood. The combined error stays below `10^−9`, inside the `10^−6` reserve. These are the same local density and analytic tail envelopes as G085/G087; the approximation does not authorize extrapolation outside the listed aperture.
