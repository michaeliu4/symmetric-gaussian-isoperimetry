# R246-affine-center. A finite normal-law estimate with no post-position gap

Use T245 notation for a smooth compact convex centrally symmetric stationary core, stable for ordinary even centered speeds, with \(0<a\le b\le.065\). Put \(\epsilon=b^2D,\ \Delta=N-aF,\ U_0=I-N,\ C_0=N-F\Sigma^{-1}F,\ c=\mathrm{tr}C_0\). This is a **conditional estimate**, not an exclusion or derivation of the incoming hypotheses. If
\[
 0<D\le.03,\qquad T\le.55D,\qquad \Lambda\le.40\epsilon,\qquad R\ge.08\epsilon,
\]
then
\[
                         c<1.342\epsilon.                       \tag{246.1}
\]
In particular one can free the odd gap in this passage. At other thresholds the exact inequalities below may be useful.

## 1. Two exact formulas

The best constant fit to the tangential derivative has error
\[
 \mathcal E=\min_A E\|d\nu-A\Pi\|^2=Q-\mathrm{tr}M U_0^{-1}M
 =c+R-b\mathrm{tr}\left[C_0(F^{-1}+bU_0^{-1})C_0\right].          \tag{246.2}
\]
Here A in the minimum is any constant ambient matrix. Indeed write \(M=F-bN,\ N=F\Sigma^{-1}F+C_0,\ U_0=\Sigma-bF\); thus \(M=F\Sigma^{-1}U_0-bC_0\). On expanding the middle expression use \(R=Q-1+b\mathrm{tr}NF^{-1}N\); all mixed traces cancel, without commuting any matrices. Also \(0\le c\le D\) by the position fit. Since \(Q=1-B-\Lambda>.995\), R27 gives \(F\succeq b(I+2N)/(3-Q)\), \(M\succeq bQ I/(3-Q)\succ.496 b I\). Since \(U_0\succeq FN^{-1}F-bF=MN^{-1}M+bM\),
\[
                 \mathcal E\ \ge\ c+R-4.1 c^2.                  \tag{246.3}
\]

Now set \(x=\mathrm{tr}(A/s)^3,\ \theta=sx,\ \Psi=A+\theta\nu\nu^\top,\ C=E\Psi,\ Y=\operatorname{Var}\Psi\), restoring \(A=d\nu\). In particular \(\mathcal E\le E\|A-C\Pi\|^2=Y-E|(\theta I-C)\nu|^2\). G170 and the **support-centered** test \(\Psi-pC\) give
\[
 (2-B)Y\le 1.611 EK+b^2T-B\Lambda
         + b E\theta^2(\theta-a)+4 C:E P\Psi .                   \tag{246.4}
\]
Indeed \(\Psi=s W\) with W of G170; \(|W|^2=1+x^2\). Its ground-state identity from V95 gives
\[
 \mathcal Q(\Psi)+2E|\Psi|^2
 = E[q|\nabla W|^2+(b s^3 x-K)(1+x^2)]
 \le 1.611 EK + b E\mathrm{tr}A^3 + bE\theta^3 .
\]
Apply \((\mathscr L-1-q)p=B-2p\); the centering terms on the right are \(-B|C|^2+4 C:E P\Psi\), since \(P=p-1\). Now \(E\mathrm{tr} A^3=bT+a(Q-\Lambda),\ |C|^2=Q+E\theta^2-Y\), proving (246.4).

Crucially, the large isotropic portion of C is explicit. Set \(j=E(\theta-a)^2/\epsilon\). Then
\[
 C:E P\Psi
 = v+a E P(\theta-a)+(C-aI):E P(\Psi-C)
 \le v+a\sqrt{v\epsilon j}+\sqrt{(D+\epsilon j)vY}.             \tag{246.5}
\]
Use \(a\,\mathrm{tr}A=p-B\) and \(|C-aI|^2+Y=D-\Lambda+\epsilon j\). This saves a factor \(\sqrt D\) in the indefinite tangent-covariance cost.

## 2. No fourth-moment input for the normal block

Let \(m=Es,\ h=E(s-m)^2(s+m)/\epsilon\). For \(f=s-mp\) the exact identity in T245 §2 is
\[
 EK+\mathcal Q(f)+2E f^2=b^2T+B(\operatorname{Var}s-\Lambda).
\]
Since \(\operatorname{Var}s\le2Ef^2+2v\le2Ef^2+\Lambda\), we have \(EK+\mathcal Q(f)+2(1-B)Ef^2\le b^2T\), and \(\operatorname{Var}s<.953\epsilon,\ m>.997\). Also
\[
 \epsilon h=\operatorname{Cov}(q,s)
 =m\Lambda+2E P f+\mathcal Q(P,f)
 \le m\Lambda+\sqrt{\Lambda b^2 T/(1-B)}
\]
by Cauchy and \(\mathcal Q(P)=\Lambda-2v\). Hence \(h<.871\).

Since \(\theta\in[0,s]\),
\[
 E(s+m)(\theta-a)^2\le(2.5j+h)\epsilon.
\]
Indeed for \(s>1.5m\), \((s-1.5m)s^2\le(s-m)^2(s+m)\), and \(|\theta-a|\le s\). As \(E q(\theta-a)=bT-a\Lambda\), subtraction of \(m^2\) from q gives
\[
 m^2|E(\theta-a)|\le bT+a\Lambda+\epsilon\sqrt{h(2.5j+h)} .     \tag{246.6}
\]
For \(\bar x=E\theta/m\), V95 applied to \(s(x-\bar x)\), with \(s^3\le1.25m q+(s-m)^2(s+m)\) and \(q|\nabla x|^2\le4 K/3\), gives
\[
 (2-1.25b) E q(x-\bar x)^2\le\tfrac43 EK+b\epsilon h .
\]
Decompose \(\theta-a=s(x-\bar x)+a(s-m)/m+(E\theta-a)s/m\). By (246.6), the triangle inequality gives
\[
 \sqrt j\le
 \sqrt{\frac{(4/3).55+.065(.871)}{2-1.25(.065)}}
 +\frac{.065\sqrt{.953}}{.997}
 +\frac{\sqrt{.03}\,[.55+.065^2(.40)+.065\sqrt{.871(2.5j+.871)}]}{.997^3}.
\]
At \(j=.68\) the right side is under .820, and its ratio to \(\sqrt j\) decreases; hence \(j<.68\). Expand \(\theta^2(\theta-a)=(\theta+a)(\theta-a)^2+a^2(\theta-a)\). By (246.6) and the preceding tail bound,
\[
 \frac{b E\theta^2(\theta-a)}{\epsilon}
 \le .065[1.565(.68)+.871]+
 \frac{.065^2}{.997^2}\,[.55+.065^2(.40)+.065\sqrt{.871(2.5(.68)+.871)}]<.129 .
\]

## 3. Conclude

Put \(y=Y/\epsilon\). Equations (246.4–5) now imply
\[
 1.995 y\le 2.611(.55)+.129+4(.20)
   +4(.065)\sqrt{.20(.68)}+4\sqrt{(1+.065^2(.68))(.03)(.20)y}
 <2.462+.311\sqrt y.
\]
Thus \(y<1.42\) (clearance at 1.42 exceeds .00030). By (246.3) we have \(c(1-4.1c)<1.34\epsilon\). Using \(c\le.03\) first gives \(c<1.53\epsilon,\ 4.1c<.00080\), and a second substitution gives (246.1). All comparisons are ordinary, with no odd stabilization on a spare line and no local numerical search.