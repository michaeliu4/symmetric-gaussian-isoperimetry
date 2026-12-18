# Independent analytic reconstruction of the medium-pressure joins

This supplements `reports/medium.md`. The reference is `base-edition`. It addresses the local analytic paths left open in the first pass. It assumes the shared contact/regularity and ordinary-stability preliminaries, R27, the scalar knot bounds, and the upstream angular/Simons estimate with integrated price .62. It does not assume any terminal exclusion while establishing entry. All matrices below are ambient matrices; symmetry is asserted only where justified.

## 1. Normalization and a corrected factor

Use the common identities F=M+bN, Sigma=I-N+bF, N=F Sigma^{-1}F+C, tr C=c, a tr F=1, and tr N=1. Define J=N F^{-1}, G=J-aI, R=EA^2-N+bNF^{-1}N, Gamma=tr R+Lambda and epsilon=b^2D. Then GF=N-aF is symmetric and tr GF=0. In particular GN=NF^{-1}N-aN is symmetric, and

\[
G:(N-aF)=\operatorname{tr}(GFG^\top)=\Gamma/b,
\qquad E(\nu^\top G\nu)=\Gamma/b=bD\gamma.
\]

**Concrete correction:** `R260-full-gradient.md`, line 43, writes Gamma=G:(N-aF). The right formula is **Gamma/b=G:(N-aF)**. Its immediately preceding displayed value Ef=bD gamma is already correct, as are G304 and all subsequent normal-square prices. This is a normalization typo in the justification, not a changed terminal bound. The archived source was not edited.

Set S=Sigma^{1/2}, U=S^{-1}FS^{-1}, J0=S^{-1}CS^{-1}. The useful relation is

\[
\Sigma^{-1}=I-bU+U^2+J_0.
\]

For b<2, P_U=I-bU+U^2 is positive definite. Hence Sigma<=P_U^{-1}. In an orthonormal U eigenbasis,

\[
(\Sigma J_0)_{ii}=1-\Sigma_{ii}(1-bu_i+u_i^2)\ge0.
\]

Thus the positive diagonal weights used in G302/G305 and the polar notes are valid **despite noncommutation**. Positivity would not follow from two unrelated positive matrices; the inverse identity is essential.

## 2. The common fit and the signed trace mixture

Let L0=M(I-N)^{-1}. Expanding with M=F Sigma^{-1}(I-N)-bC gives

\[
\mathcal E=E|A-L_0\Pi|^2
=c+\operatorname{tr}\mathcal R
-b\operatorname{tr}[C(F^{-1}+b(I-N)^{-1})C].
\]

This is R246.2 with no change of hypotheses to a narrow numerical aperture. It gives both the ordinary upper E<=c+tr R and the scalar lower obtained from a norm bound on the inverse bracket. Let Psi=A+theta nu nu^T, Cpsi=E Psi, and xi=(theta I-L0)nu. Tangent and normal columns are pointwise orthogonal, and E(A-L0 Pi)=0. Therefore

\[
\operatorname{Var}\Psi=\mathcal E+E|\xi|^2-|E\xi\nu^\top|^2
\ge\mathcal E+(1-\|N\|)E|\xi|^2.
\]

This proves the common normal-column lower bound in S17/S19 and explains why its subtraction is a joint fit, not a second expenditure of the same stability slack.

For V=Psi-p Cpsi and P=p-1, the exact centering identity is

\[
\operatorname{Var}\Psi=E|V|^2+v|C_\Psi|^2+2C_\Psi:E(PV).
\]

Split Cpsi at aI/(1+D). The trace of V is theta-p Etheta+bP. The remaining matrix pairing is bounded by Cauchy against **the same** E|V|^2. This recovers S16 (1), including its displacement-dependent square root. The signed covariance may replace a fraction beta=mu m^2(1+D)/(2y) of the scalar trace estimate only when 0<=beta<=1. This condition holds at every active use:

- S16 uses mu=.97 and the R27 trace bound 1+D<=y(2+.0324*.816), so beta<1.
- R256 uses mu=1, D<.366 and y>.70; even m^2<=1 gives beta<1.
- S17 A uses 1.29(1.24)<1.60; S17 B and S19 use 1.3055(1.20)<1.60, with y>.80.

The remaining coefficient of t after the signed substitution is nonnegative. Thus the use of the upper t endpoint is legitimate after combining the signed term, rather than before it. The actual scalar contractions are reproduced in `check_s16.py`, `check_s17_s20.py`, `certify_r256_257.py`, and `certify_r263_266.py`. The latter two prove positivity on the whole continuous ray by rational Bernstein coefficients. They do not merely sample z=0 and 1.

For the least-ray argument, the previous entry places the body in the z=1 box. If the least feasible z were positive, some upper face would be active. The strict normal, size, gamma, lambda and angular comparisons rule out every active face at that same z. No mixing of bounds from different bodies is involved. At z=0 the comparisons remain strict. S18 then establishes the stronger row-B premises independently; S17 A alone does not do so.

The S19/S20 weighted normal floor follows from the tangent to t^2 at gb:

\[
E|B_m\nu|^2/\epsilon\ge g^2(1-c/D)+2gr.
\]

The S19 replacement n>=.237+.420D+.99(r-.425D)_+ follows because .99*.425>.420 and g^2(1-e)>.237. In S20 the top spectral atom gives h^2(h+.305b)<=1.098 bDr. With D<=r/.424, substitution h=.015+1.56r gives a strictly positive cubic; its adverse quadratic has negative discriminant. This controls the derivative fit before the scalar repricing. The support and normal variance improvements are not treated as independent slacks.

## 3. Independent derivation of the mixed fit and the shear

For V0=L(Y nu^T-F), with L constant, the row Gram of the centered even matrix is

\[
\mathcal B=(3-Q)F^2-b(FN+NF)-bF\succeq0.
\]

To derive it, the uncentered vector form is Q(Y_i nu,Y_j nu)=-b F_ij. Expanding the constant centering adds 2(MF+FM)+b(NF+FN)-(1+Q)F^2; inserting M=F-bN gives the formula. Conjugating by S^{-1} and using the preceding diagonal-weight identity gives exactly the G302 weak-axis Gram. When L=S^{-1}ell S^{-1} and ell=(a-U)_+ sqrt(gb/U), the identity t ell(t)^2=gb(a-t)_+^2 produces the smaller weak-side price in G305. The retained negative diagonal Gram term has the correct sign.

Let Hn=E[(theta I-J)nu nu^T] and Dbar=F-J Sigma=-CF^{-1}Sigma. Directly applying the Jacobi operator to V0 gives

\[
Q(V_0,\Psi-E\Psi)
=-2L:\mathcal R+L(2F-bN):\bar D
+L(2F-bN-bI):H_n+LF:\operatorname{Cov}(q,\Psi).
\]

Indeed A Psi=A^2, and E Psi=J+Dbar+Hn. Inserting these into the uncentered pairing cancels the JM and JN terms. This independently recovers G303.4, including the order CF^{-1}Sigma; no commutation of C,F,Sigma is permitted. Replacing constant F by pF changes the last covariance to 2LF:E(P Psi), exactly as in G302.3. All numerical bounds from the .15 G303 theorem are reset in G305; only these algebraic identities and the tilt construction are reused at .18.

For the shear use the positive space U_odd direct-sum J_even of T246. Let Adual be the original radial pair, Bdual=(G nu,f), f=nu^T Gnu, and D_h=(hnu,h). Integration using Lnu=qnu gives

\[
\langle B_{\rm dual},D_h\rangle
=D(f,h)+bGJ:T_h-B(Ef)(Eh),
\]

because E(q-1)fh from the odd part cancels E(1-q)fh from the even part. Further,

\[
\|B_{\rm dual}\|^2=\operatorname{tr}(G\mathcal RG^\top)
+D(f,f)+E(1-q)f^2-B(Ef)^2.
\]

For the radial pairing, EL nu nu^T=-B(N-aF) and D(L,f)=2E(L-BP)f yield

\[
\mathcal P_0(f)=G:\mathcal R-bD\mathcal N+b\Gamma/2+(b^2/2)EPf,
\]

and the full radial-pair/Bdual cross is this quantity **plus** G:R. Polarizing Adual+b beta Bdual-b sigma D_f therefore gives G304.2 and G304.3, including the negative Ef^2 term and the matrix order GJ. Adding or subtracting the constant test D_1 gives the changed terms in G308/G309/G310. These are changes to one pair of variational tests, not independent estimates that can be added twice.

There is a short independent justification of the reciprocal dual step. For centered even h, put ell(h)=E(hat f h)-q0 D(f,h). Translating h by -q0(f-Ef) in the variational supremum gives

\[
\|\ell\|_{-1}^2
=q_0^2D(f,f)-2q_0E(f\hat f)
+\sup_{u:\,Eu=0}[2E(\hat f u)-D(u,u)]
\le q_0^2D(f,f)-2q_0E(f\hat f)+E\frac{\hat f^2}{1+|A|^2}.
\]

The last inequality follows from ordinary even stability and enlarging the supremum to all measurable u. This proves the favorable negative cross term used by the terminals. It cannot be replaced by the sum of two independently squared errors. The corresponding scalar reciprocal majorants and strict negativity of C_a are checked in `check_shear_bounds.py`; its C_a is affine in D, so the two checked endpoints suffice.

## 4. Full reciprocal polar, signed compensator, and fourth moments

For any deterministic predictor L0 and H=H^T, set Z=A/p-L0 Pi, Delta=E(A/p)-EA, v=EP^2. Then

\[
E|Z|^2=\Psi_2-Q+\mathcal E-2L_0:\Delta,
\qquad \Delta=-EPZ+L_0E(P\nu\nu^\top).
\]

Completing against H-2sL0 proves

\[
H:\Delta\le s(\Psi_2-Q+\mathcal E)+\frac v{4s}|H-2sL_0|^2
+EP\nu^\top(H-2sL_0)L_0\nu.
\]

The expanded square contains the compensator **-v H:L0**. T261 retains it. T264 discards it only after proving Sym L0>=0, which makes it nonpositive for H>=0. T265 uses the same identity with symmetric U while keeping H=G^TG; changing the predictor does not permit changing H to (U-aI)^2.

The fourth-normal estimate used in the covariance clip follows directly from ordinary stability. For k=nu_e/p, h=pk^2, m=Eh, N_e=E nu_e^2, support-centering gives Q(h)>=(B+2)m^2-4mN_e>=-2N_e^2. The quotient equation gives

\[
3E p^2 k^2|\nabla k|^2=E(p^2-Bp)k^4,
\quad Q(pk^2)=-\tfrac23E p^2k^4-\tfrac B3Epk^4.
\]

Thus E(nu_e^4/p^2)<=3N_e^2. This derivation needs no spare dimension or post-position spectral gap.

For a positive matrix A0, f0=nu^T A0nu and f1=min(f0/p,||A0||) satisfy P f0<=P f1+P^2||A0|| and Ef1>=(1-sqrt(3v))Ef0. The fourth moment gives E f1^2<=3(Ef0)^2. Cauchy after centering f1 produces the T265 clipped covariance factor sqrt(3-(1-sqrt(3v))^2), with its required v cap. This is a genuine improvement over uncentered Cauchy, and it preserves the compensating -v tr T term.

For T=Sym(HU), the noncommutative decomposition is

\[
T=G^TUG+\operatorname{Sym}(G^T[G,U])
\succeq-\tfrac14[G,U]^TU^{-1}[G,U].
\]

This follows by completing the U-weighted matrix square. It justifies the trace bound on T_- and hence the positive/negative covariance split. The numerical matrix norms, fourth-trace constants, and negative-trace prices were separately replayed in `check_polar_inputs.py`; the final piecewise covariance and reciprocal completions are in `certify_polar_prices.py`. The latter includes both local-r branches in T261/T264 and the T267 trace-stability bound over its full B,D rectangle.

For T267 let W=A/p-U Pi and J=U-aI/2. The multiplier H-2sJ is symmetric, so only Sym W pairs with it. Since

\[
|\operatorname{skew}(U\Pi)|^2=|\Pi U\nu|^2/2,
\]

the squared fit loses exactly eta epsilon/2. The trace identity tr Delta=-b(Ep^{-1}-1) gives the additional **+s B delta** when replacing U by J. Expanding the same completion yields the displayed T267 formula, including +av tr H/2. The improved scalar reciprocal estimate for Psi-Q+Bdelta, not merely the older Psi-Q estimate, is essential. It passes the exact full-box test in `certify_polar_prices.py`.

## 5. Derivative output projection

For G=V+K with V symmetric and K skew, GN symmetric implies [V,N]=-(KN+NK). Taking traces yields

\[
E|V\nu|^2=E|G\nu|^2+E|K\nu|^2.
\]

The scalar mean is Ef=bD gamma. Therefore the normal part subtracted in E|Pi Vnu|^2 pays the skew square when the displayed norm bound is below (Ef)^2. This is the exact mechanism in R260/R267; it is not a triangle-inequality estimate that would cost a first-order skew term.

Next, splitting A=L0 Pi+(A-L0 Pi) gives grad f=2A Vnu. Only the residual factor may have V replaced by V-cI, since it kills nu. Its operator price is half the spectral width, whereas the main fitted derivative is left unchanged. This produces the R260/R267 estimates.

For R269 the stronger identity is

\[
E|A-\Pi L_0\Pi|^2
=E|A-L_0\Pi|^2-E|\Pi L_0^T\nu|^2.
\]

It is just orthogonal projection of the **output** column. Projecting the input alone would not give this saving. The lower bound on the subtracted normal energy and its scalar normal-component correction use the same f whose variance is bounded by ordinary even stability. Consequently the F(W) term is retained until the one-variable opposition is formed. The right side divided by W is decreasing because every occurrence is a nonnegative constant, a square root of W^2 with nonnegative constant/linear additions, or a positive affine term, divided by W. The contradiction may therefore be tested at W=W_*.

The full continuous h oppositions, including the joins h=.05 and h=0 and the R269 endpoint h=.06, are checked in `certify_gradients.py`. The R260 root chord is verified by squaring, a shorter alternative to checking the claimed concavity of the square root. These checks are on continuous intervals, not a grid.

## 6. Exterior integral and actual support joins

For R_u(z)=integral_0^z r/(1+ur)dr, Jensen in the curvature-square weights gives the one-axis exterior majorant F(q,theta). Its u-concavity through q=3 follows by integration by parts applied to J_u^2/R_u':

\[
(q+1)\int J^2\le\int (J^2/R')'\le2\int JR'\le\tfrac83\int K.
\]

As q<=3, q integral J^2<=2 integral K, giving F_uu<=0. The change to w=sqrt(2R_a(z)) has dz/dw=w/z+aw. The differential barriers z>=w+aw^2/3 and, when aw<3, z<=w/(1-aw/3) imply R_a'(z)<=w/(1+2aw/3). For aw>=3 that inequality follows from R_a'<=1/a. Thus it is global. With a>=b/2, integrating dJ/dw=w R_a' gives the h-integral damping in T263.

The multiplier is bounded by exp(-psi), with psi=bw(1-2y/3)+b^2yw^2/3+byw^3/3. The upper Taylor polynomial 1-psi+psi^2/2 is valid for all psi>=0. The polynomial bound for the h integral is also valid on the unbounded w ray. Gaussian moments of these polynomial majorants were independently integrated at 80-digit directed precision; no truncated numerical quadrature or unproved tail cutoff was used. Convexity in y follows because psi is affine in y and the other polynomial factor is positive. Monotonicity in b uses the derivative bound stated in T263; it also preserves the .30(b_*-b) discount before the mean-slope comparison.

The derivative lower bound D_b' was independently reconstructed by integrating every monomial of the two-variable wedge measure e^{-z^2}r(r+b)dr dz. The exact resulting expression equals T260b's polynomial. At b=.18,.20,.22 it gives respectively >.14163182, >.13872835, >.13554099. The companion lower N and upper -D_b'' values reproduce all active constants. The compact radial/cross majorant pairs and the final mean-slope inequalities are all checked in `analytic-exterior.py`.

For the unbounded tail, theta>=a as soon as s^2>=1+D, by theta>=s/sqrt(d). Hence the angular cross term is favorable. Above sqrt(3), compare F(q,theta) to F(3,theta), retain the estimate at q=3, and check the derivative of the remaining radial inequality. Its minimum occurs at s=sqrt(3),t=1 and is strictly positive. This avoids extrapolating the u-concavity beyond q=3. T263's smaller last damping factor .698 is used only in its contradiction region y<=.70; T263b uses .700 when y can reach 1. The narrow .700 margin is >0.00005197.

The S21 .167–.171 join was replayed explicitly. Its preliminary H/b bound is <.214218468 (margin >1.53e-6 beneath .21422), and the final H/(bD) bound is <.963409 beneath .967. Hence no unsupported linear-support seam remains.

## 7. Local conclusion and scope

The additional reading and reconstructions close the local analytic paths identified in the first-pass report. The active S16–20 fit chain, R256/257 and R263/265 continuous contractions, S18/R264/R266 tightenings, G307/S25 normal caps, S24/S24a exterior prices, G302–304 mixed identities, T261/264/265/267 reciprocal costs, and R260/267/269 derivative projections fit their consumers with the same actual core and without circular use of a terminal conclusion. No failed local estimate was found; the R260 normalization typo above should be corrected in an eventual exposition.

This is an independent mathematical audit with exact/directed finite checks, not formal verification. It remains conditional on the shared upstream contact/regularity, ordered-knot, R27/T213 and angular/Simons foundations. The compact-core hypotheses, effective dimension n=d+1, actual contact identity and all open/closed pressure endpoints remain as recorded in `reports/medium.md`. It proves no global equality classification and makes no priority or publication claim.
