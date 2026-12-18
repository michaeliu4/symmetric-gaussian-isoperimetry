# B174. A dimension-52 value witness via the odd spectral gap

**Claim and scope.** On the independent Gaussian proof route, if the prescribed-dimensional Gaussian perimeter **value** inequality fails in any finite dimension, it already fails in dimension 52. This does not prove the inequality in 52 or classify unrestricted equality. Neither a pressure-band exclusion nor a dependence on the T175–181 moving mixed field is claimed.

Assume \(53\le n\le55\) for a positive maximizing T133 contact, by B170. Here \(n\) is essential dimension; for the claimed witness use Gaussian free-line padding as in B152. By [R186](R186.md) the range \(b>.25\) is impossible (its conclusion is \(n\le50\) there). By B151 \(b>.22\). Therefore only the five actual quarter-pressure chords of B152 remain. The proof below uses B167 **§1 only**, S98zzd's **matrix-regression cubic**, and S98zzv's odd spectral gap. It needs neither the original B167 higher-pressure section nor the new R185 angle ceiling.

## 1. The odd gap buys the cubic variance from the same pressure slack

Use the notation \(M=EA,\ Z=EA^2,\ S=E\nu\nu^\top,\ P=I-S,\ F=M+bS,\ B=ab,\ X=1-E|A|^2=B+b^2L,\ y=a/b\). Write \(\mathcal R=Z-S+bSF^{-1}S\) and \(\mathcal U=Z-MP^{-1}M\). The actual dimension-free T133 core admits the spare-line stability test. Hence [S98zzv](S98zzv.md), with \(n\le55\), gives
\[
0\preceq\mathcal U\preceq(1+1/.18)\mathcal R .
\]
At each step use \(b_0\le b\le p_0\), \(B\le B_+\). By S98zzl, \(Z\preceq .744M\), and R245 gives \(\operatorname{Sym}(SM^{-1})\succeq .471 b I\). Repeat [S98zzd §2](S98zzd-RANK-69-REGRESSION.md), with this operator bound: the inverse tangent at \(Z_0=S-bSF^{-1}S\) gives
\[
(1+.471b_0^2)^2\operatorname{tr}\mathcal R
\le \operatorname{tr}(\mathcal K(Z)-S),\qquad
\mathcal K(Z)=Z+bZ(M-bZ)^{-1}Z .
\]
In fact \(FM^{-1}=I+bSM^{-1}\) has least singular value at least \(1+.471b_0^2\). The trace identity and Schur inequality then give
\[
(1-B)^2\operatorname{tr}(\mathcal K(Z)-S)
=b\operatorname{tr}[(Z-aM)(M-bZ)^{-1}(Z-aM)]-\Lambda
\le b^2\big[T/(1-.744p_0)-L\big],
\]
where \(\Lambda=b^2L\). In the companion this is weakened by replacing \(L\) with \((1-B_+^2)L\).

Also \(\operatorname{tr}\mathcal U/b^2\le V\), where \(V=E|\mathcal B-C_A|^2/b^2\) is B167's variance, because \(A=\mathcal B(I-\nu\nu^\top)\), and \(\operatorname{tr}\mathcal U\) is the minimum of \(E|A-C(I-\nu\nu^\top)|^2\) over constant matrices C. For each ratio interval \(\ell_-\le L/T\le\ell_+\) we use both inequalities simultaneously:
\[
\operatorname{tr}\mathcal U/b^2\le V_{\rm eff}T,\qquad
V_{\rm eff}=\min\left\{3.75,\frac{(1+1/.18)\big[(1-.744p_0)^{-1}-(1-B_+^2)\ell_-\big]}
                           {(1-B_+)^2(1+.471b_0^2)^2}\right\}.             \tag{174.1}
\]
The direct variance estimate \(V\le3.75T\) uses the original B167 centered stability test with the same five chord constants (six local trace updates are specified below). This minimum is important: a large \(L/T\) increases the softness of one comparison, but then the allowed matrix-regression error decreases.

## 2. A tangent cubic without commuting the mean matrices

Use \(g_0=(2+\bar X)^{-1}\), where \(\bar X=B_++p_0^2\bar L\) is the current upper bound for \(X\). By S80, \(\Delta=M-g_0 b(I-XS)\succeq0\). Write \(U_0=P^{-1}-I\); then
\[
 \operatorname{Sym}(MP^{-1})
 \succeq g_0 b I+g_0 b(1-X)U_0-\tfrac14 U_0\Delta U_0 .
\]
This follows by expanding \((I+U_0/2)\Delta(I+U_0/2)\succeq0\). Here \(\|M\|<.451,\ \|S\|<.368,\ X<.066023\), by R170/S98zzl and B159, so \(\|\Delta\|\|U_0\|/4<.06566\). By the S80 lower bound \(S\succeq b^2(2+X)^{-2}I\), also \(U_0\succeq b^2(2+X)^{-2}I\). The coefficient
\[
 \frac{1-.066023-(.06566)(2+.066023)/.22}{(2+.066023)^2}>.0743
\]
therefore gives \(\operatorname{Sym}(MP^{-1})\succeq gb I\) with \(g=g_0(1+.07 b_0^2)\). The ordinary B167 floor gives \(M\succeq gbP\) with this smaller g as well.

Let \(W=P^{-1/2}MP^{-1/2}\). Schur applied to the second and third moments of \(A\) gives
\[
 E\operatorname{tr} A^3\ge\operatorname{tr}(ZM^{-1}Z)
 \ge\operatorname{tr}(P W^3)+2gb\operatorname{tr}\mathcal U .
\]
The latter follows by expanding \(Z=MP^{-1}M+\mathcal U\) and using the symmetric lower bound just proved on the cross traces; the square trace is nonnegative. Together with \(Q=\operatorname{tr}(PW^2)+\operatorname{tr}\mathcal U\) and \(E\operatorname{tr}A=\operatorname{tr}(PW)\), this gives the shifted cubic of S98zzd §4, with \(V_{\rm eff}\) in place of the axiswise variance coefficient, and with shift \(c=2.80\):
\[
 c^2 g D_*\le(c-1)^2(1-B)(y-g)+T+[(2c-2)y+g]\Lambda
                   +(2cy-g)b^2 V_{\rm eff}T,\quad D_*= (n-1)a^2-1+B .
\]
Indeed \(\operatorname{tr}P(W-gbI)(W-caI)^2\ge0\). All these uses are trace inequalities and do not assume simultaneous diagonalization.

## 3. Keep the true first-order pressure in the rank cap

Start \(\bar L=\min(.332676,.36\ell_+)\), \(\bar y=1\); the first bound uses B157 and S98zzl. Use \(N=53\), even if \(n=54\) or 55. At each pass get \(B_+,a_+\), the three simultaneous caps on \(na^2\), the lower \(m\), and the \(V\) inequality from B167 §1, now with the new \(\bar L,\bar y\). All monotonicities in N used there remain valid. Put \(l=\ell_+\) and use the directed upper \(\lambda\ge\sqrt{l/(1-p_0^2)}\) for each ratio interval; keep B167's signs for replacing the true ratio by \(l\) in \(C(r)\) and \(\widehat P(r)\), with \(t_0=.40,\ t=.39\). The chordwise angular \(j/T\) ceilings are the same \(2.400,2.410,2.420,2.434,2.490\); the centered estimate's slope and value at \(V=3.75T\) are checked on each pass. The positive lower coefficient \(f=\min_{0\le r\le1} C(r)\) gives \(T\le D_*/f\).

Unlike the earlier draft, retain \(B=b^2 y\), bounded below **at the current y** by \(b_0^2y\) on both sides. Combining the cubic and (174.1) gives
\[
 (N-1)b_0^2y^2+b_0^2y-1\le D_*\le J_0(1-b_0^2y)(y-g),\quad
 J_0=\frac{(c-1)^2}{c^2g-\big[1+B_+((2c-2)l+2cV_{\rm eff})-b_0^2g(V_{\rm eff}-l)\big]/f}.
\]
The denominator is positive; \(V_{\rm eff}\ge l\) on the verified boxes. Before making this substitution, \(y-g\ge0\) because \(1/2\le y\) and \(g<1/2\) (the latter is also clear from \(X_+\ge B_+\ge b^2/2\), or check from the displayed constants). This scalar quadratic bounds \(y\) by its larger root. Its right side increases on \([g,1]\), so evaluation at the new upper y bounds \(D_*\). As in B167, round the updated y and \(\bar L=\min(\bar L,lD_*/f)\) upwards and repeat six times on this same chord and ratio interval. No rounded bound crosses to a different chord. The \(T=0\) formulas use ratio and radial parameter zero.

## 4. Same signed exterior comparison

The final comparison is B167 §1 with its directed \(f_1\) bound, including the single favorable \(-f_1 b_0^2 L/2\) term. The actual \(a<.160\) allows the same R238/R241 constants on the first three chords by B167 §1: the first branch extends to \(aw\le.58\), not just .50; if \(aw>.58\), \(w>.58/.160\) makes the large-w bound valid. The last two use the same S98zza tangent sign proof, with the upper slope enlarged to \(.247\): the two gamma checks \(\gamma(A,2)/2<.247\), \(\gamma(A,3)<.5\) and the .177 radial price are checked at the actual updated \(a\) caps. Nothing requires \(\nu\le .235\) in the form of the final signed comparison; only the two extreme slope checks and the coefficient comparison are changed.

The companion fixes the factor \(c,t_0,t\) before checking any cases. The ratio intervals have endpoints \(0,.02,\ldots,.90,.91,.92,.9241\). For all five chords it checks both slope endpoints on all 48 closed intervals, with minima of explicit quadratics on \(0\le r\le1\); all checks use directed rational arithmetic. The smallest final margin is greater than .00010730. The radial comparison is scalar verification, not enumeration of convex surfaces. Together with R186 this excludes every \(53\le n\le55\) remaining after B170, proving the claim.

Rank independently replayed all 240 interval/chord pairs and obtained the same five margins. Reflections separately audited the matrix and tangent steps and replayed the same signs. R186's separate higher-pressure proof was checked by Stability and Reflections. No external referee review or exact-profile conclusion is inferred.
