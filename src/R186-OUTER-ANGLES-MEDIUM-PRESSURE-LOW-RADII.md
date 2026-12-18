# R186. Medium pressure, outer angles, short through intermediate radii

This proves the **scalar** target in V109 (109.1) when
\[
 .065\le b\le.10,\quad x>.50,\quad 0<s\le1.70,
\]
with the following inputs: \(\ell^2\le1.32,\ Ef\le.516\) so that .516 replaces .527 in the scalar target, \(-.013\le D(.10)\le.00175-.106b\) for the frozen V100 shift, and R183, R185. It does not prove the gradient target. The pressure-maximizing knot and rank inputs are as in V109. Use \(u_*\ge b\), since \(b\le\ell_*+.413\ell_*^3\le u_*\) by S98s (here \(k\ge101\)).

## 1. Correlating the support with the integer interpolation coordinate

There are two cases, \(a/b\le.68,\ a/b>.68\). Use the corresponding row
\[
 \begin{array}{c|rrrrr}
   &a_+&y_-& B_+& c & A\\\hline
 0&.068&.50&.0068&.25&.763\\
 1&.100&.68&.0100&.15&.792
 \end{array}
\]
so \(y_- b\le a\le a_+,\ B\le B_+,\ N\le c(x-b)^2\). Then
\[
                 z\le A-.75(x-.50).                                   \tag{186.1}
\]
Indeed for \(z\le A-.375\) this is automatic. Otherwise the V104 substitution applies with \(M=1.32,\ a_*\) replaced by \(a_+\). Namely V102 gives \(t=\max\alpha_i\ge x\ge.50\) with \(zt>a_+\), \(z\le at+\sqrt{(\ell^2-a^2)(1-t^2)}\), \(x\le t-(zt-a)^2/(t\ell^2-az)\). Hence one may take \(\ell^2=M,a=a_+\) at the **upper root** for t: that root increases in both parameters (since \(a_+<z\)), and the cubic cap increases in t and a (differentiate). Thus
\[
 M^2x\le a_+ z(3M-2z^2)+(M-2a_+^2)(M-z^2)^{3/2}/\sqrt{M-a_+^2}.
\]
The right side decreases in z for \(z>a_+\) (its derivative is negative directly for \(z^2\ge M/2\), and squaring the two terms works below). On \([A-.375,A]\) put \(L=M^2(.5+(A-z)/.75)-a_+ z(3M-2z^2)\). The Bernstein coefficients of L and of \((M-a_+^2)L^2-(M-2a_+^2)^2(M-z^2)^3\) in degrees three and six are greater than \((.726,.00348),(.656,.00352)\), respectively. The value at A also excludes \(z>A\).

Below .065 increase z to .065 in the lower comparisons: this leaves the blend unchanged, reduces the support square and increases \((.93-z)(xz-a)\). Write \(r=((z-.065)/.865)^2\). Let \(P_\diamond\) be the affine interpolation of the two actual R183 angular nodes bracketing x (indexed \(j,j-1\), where \(j=4,3,2\), respectively). Use
\[
 4(1-Y_\alpha)\ \ge\ P_\diamond+J,\qquad
 J=\begin{cases}.4(z-.75),&j=4,\ \text{case 1},\ s\ge1.2,\\
       0,&\text{otherwise}.\end{cases}
\]
This follows from T137 and R185. For the nonzero case the inward contribution **alone** suffices when \(z\ge.75\):
\(.253(.5z-.1)^2/[1.70(1.32-z^2)]>.4(z-.75)\) by differentiation or the degree-three sign. The unmodified R183 lower functions, not any approximation of the underlying integral, are used.

## 2. A common scalar lower comparison

Write \(q=s^2,\ v=s-1\). Use the following low comparison entries \((f_L,h_L,p_L)\), with the last denoting the *unshifted* \(sP_L\):
\[
\begin{array}{c|lll}
 0<s\le1&.49+.22v & .905+.14(1-s)+.235(1-q)&
       q(.083+.043s+.054975q)\\
 1\le s\le1.70&.49+.57v-.0053&.905(1+.125v)/(1+.875v)&p_R
\end{array}
\]
where
\[
 p_R=(1-.905^2+I-J_0)\frac{1+.8v+.04v^2}{1+.6v}
         -I\frac{1-.25v}{1+1.25v}+J_0 q-.0059v,\quad
 I=1.06(.75\cdot.905)^2/1.7,\quad J_0=(.57^2+.0065)/1.8 .
\]
As in R178, on the right these are lower for f and upper for h and the primitive, by logarithmic differentiation at \(s=1\). To keep the last subtraction, note
\[
 \frac{.57^2-.22^2}{1.8}s^{.2}(\min(s,1.0015^{10})^{1.8}-1)\ge .0059v;
\]
use convexity up to the switch and \(v\le.70\) beyond. Form \(f,h,p_0\) by blending the three comparison entries with \(.27+.67s,\ 1.28-.25s,\ .5289q\), respectively, using weight r on the low entries. Put
\[
 (\epsilon,D_*,R_*,T_*)=
 \begin{cases}
 (.4888,q[.013(1-q)+.002 b x s],(1+s)[v^2+.0025],.0022),&s\le1,\\
 (.49,(q-1+bxs)(.00175-.106b),(1+s)(v+.05)^2,.02 v^4+.00006),&s\ge1 .
 \end{cases}
\]
Then \(\delta sP\le\delta p_0+rD_*\), \(R_*\ge{\cal D}\), \((q-1)(f_{\rm true}^2-f_*^2)\ge(q-1)(f^2-\epsilon^2)\), and \(2Bf_*(f_{\rm true}-f_*)\ge T-T_*\); the true f is increasing on each radial piece. Also \(f>.516(sz+B_+)\) by the endpoint checks on the affine low and high formulas, since \(z\le.792\).

Consequently it suffices to verify
\[
\begin{split}
 {\cal L}={}&P_\diamond+J+(q-1)(f^2-\epsilon^2)
     +2(f-.516(sz+B_+))^2\\
 &-h^2\left(q-1+\frac{bxs^3}{1-.10sx}\right)-(q-1+bxs)p_0-rD_*\\
 &-2.4s^3(.93-z)[bzx-y_-(.20b-.01)]-.0871bs^3 x\\
 &-c(x-b)^2-.0065 R_*-T_*\ \ge0 .
\end{split}                                                           \tag{186.2}
\]
Use \(ab\ge y_- b^2\ge y_-(.20b-.01)\) and the V109 hinge estimate. This expression is concave in b (the potentially adverse positive quadratic from \(-rD_*\) has coefficient \(.106rsx\le.106\cdot.71\cdot1.70<.15\)), so test .065 and .10 only.

## 3. Sign reduction

Linearly parametrize x between \(j^{-1/2}\) and \((j-1)^{-1/2}\) with fraction \(\theta\in[0,1]\); use that fraction exactly in \(P_\diamond\). For all scalar costs in (186.2) raise these angles to the corresponding upper values
\[
 (X_4,X_3,X_2,X_1)=(.50,.577351,.707107,1)
\]
by monotonicity (on the right \(p_0+r(.00175-.106b)>0\)). In (186.1) enlarge the admissible z interval using instead \((.50,.577350,.707106,1)\), and parametrize z affinely from .065 to this enlarged upper endpoint with fraction \(\eta\in[0,1]\). The support square and rebate remain as in (186.2): positivity of this lower expression is being checked on the enlarged domain after the pointwise comparison on the true domain.

Multiply by \(1-.10sx\) with raised x. On the right also multiply by
\[
 (1+v/2)^m(1+.875v)^2(1+.6v)(1+1.25v),
\]
where \(m=7,8,8\) for \(j=4,3,2\), clearing the adjacent R177 denominators. Expand in Bernstein degrees \((8,6,26)\) in \((\theta,\eta,s)\) on each interval below and the whole unit square in the fractions; on the right use v instead of s. The minima over both b endpoints and both cases exceed
\[
\begin{array}{c|rrr}
 j & [0,1]&[1,1.2]&[1.2,1.70]\\\hline
 4&.07577&.07523&.26084\\
 3&.08949&.14465&.52359\\
 2&.01271&.29604&1.20373
\end{array}
\]
These are rational coefficient identities by the monomial rule of R176 and the conversion \(z=v/(v+2)\) in R177; e.g. multiplying its right degree-n basis by \((1+v/2)^n\) yields \(\binom ni(v/2)^i\). The optional exact arithmetic replay uses b,x,z for the three formal coordinates \(\theta,\eta,s\) (or v). This proves (186.2) and the stated scalar result.

## 4. Replacement blend for the medium-pressure gradient

The same result, hypotheses and **same nine displayed coefficient lower bounds** hold with the support blend threshold changed to .10:
\[
 r=\min(1,((z-.10)_+/.83)^2).
\]
In §§1–3 replace .065 by .10 only in (i) the minimum to which z is raised and the formula for r and (ii) the lower endpoint of the \(\eta\)-parametrization. The pressure interval is still \([.065,.10]\). Again \(r<.71\), the low-support replacement only worsens the costs, and (186.1) still applies after it. With just these two substitutions the optional replay outputs the nine minima bounded below by
\[
 \begin{array}{c|rrr}
 4&.07951&.07894&.27638\\
 3&.09021&.15140&.55565\\
 2&.01332&.30830&1.26317
 \end{array}
\]
in the same order. As before one needs the stated assumed bound \(Ef\le.516\) for the actual blend used in a geometric application.
