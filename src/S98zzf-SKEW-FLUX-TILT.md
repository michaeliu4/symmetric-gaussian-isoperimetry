# S98zzf. A skew-flux angular estimate for the tilted normal

**Scope.** Under the exact T133 contact and R165, R172–173 hypotheses of S98zze, \(.20\le b\le.22\), one has
\[
 Z\prec.70M,\qquad
 \boxed{\ L\ge.10\ \Longrightarrow\
     R>.219\Lambda,\quad L<.981 T\ },\qquad T<.316.
\]
In particular the positive direction coefficient in B146 can be multiplied by \(1.0979\) rather than \(1.0744\), under the same condition \(L\ge.10\). These are necessary conditions, not a pressure exclusion. Besides the inherited inputs the proof uses only ordinary even stability, skew divergence and scalar inequalities.

Use the notation of S98zze §1, in particular \(\Lambda=1-Q-B=b^2 L,\ Q=Eq,\ B=ab,\ C=SF^{-1}\), and \(\mathcal R=Z-S+bCS\succeq0,\ R=\operatorname{tr}\mathcal R\). For even mean-zero functions denote the ordinary stability form by \(\mathcal Q(g)=E|\nabla g|^2-E(1+q)g^2\).

## 1. A second normal-slot bound

S98zze gives \(T<.320,\ L<.336\) (the latter is immediate also for \(L<.10\)). By R165 §5, its residual \(R_0=T-k\) satisfies \(R_0<.081+.205 L<.150\). Thus in R165 §2,
\[
 v\le (\sqrt L+\sqrt{R_0/.9516})^2/2<.477,\quad
 N\le\frac{2.374 k+.22(L+\sqrt{LR_0/.9516})}{1.725}<.513.
\]
The bounds with the actual \(L\) in place of \(lT\) follow directly from the same inequalities before substituting the upper ratio (or take \(l=L/T\) in the comparison when \(T>0\)). Retain \(M\prec.483I,\ Z\prec.268 I,\ Q>.934,\ M\succeq.480bI\).

If \(Ze=c_*Me\), \(|e|=1,\ c_*\ge.70\), the R172 §2 compression gives
\[
 r=\frac{|Me|^2}{e^\top Ze}
 \le\frac{.22 T}{.70(.70-.22(1.232-T))^2}
 <.40332
\]
by monotonicity through \(T=.320\). But R172 §2 with \(\epsilon=.16\) now requires
\[
 1\le \frac{.22(.513)}{.480(.483)}
       \left[\frac{.483+.22(.480)}{.70}-r\right]
 +\frac{(.934-.0484(.477))r/.84+.0484(.477)(1-r)/.16}{.934-.268}.
\]
The endpoints give \(<.62599,.99898\), impossible. Hence \(Z\prec.70M,\ S\preceq.70F\), the latter as in S98zze §1. In particular \(M^2\preceq S\preceq.828M\). The S98zzd §2 sandwich strengthens to
\[
 \operatorname{Sym}(SM^{-1})\succeq.075I,\qquad
 \operatorname{Sym} C\succeq.073I .
\]
Indeed with \(\alpha=.096,\beta=.483,c=.828\), the squared difference
\(\alpha\beta(c+x-.15)^2-(cx-x^2)[c(\alpha+\beta-x)-\alpha\beta]\)
is convex on \([\alpha,.469]\), with value \(>.000378\) and derivative in \((-.000495,0)\) at .151, hence positive there. It is concave thereafter to \(\beta=.483\), with value \(>.05698\) at that endpoint, proving the first inequality. For the second use \(I-bC=MF^{-1}=(I+bSM^{-1})^{-1}\), of operator norm \(\le1/(1+.075 b)\).

## 2. Angular covariance without a commutation hypothesis

Set \(g=\nu^\top C\nu-m_C,\ m_C=\operatorname{tr}CS=a+(\Lambda+R)/b,\ C_0=C-aI,\ c_0=m_C-a\). Define
\[
 Y=\operatorname{tr}(C_0 Z C_0^\top),\quad v_g=E qg^2,\quad
 W=Eg^2+\mathcal Q(g)=E|\nabla g|^2-v_g .
\]
Then
\[
             32 W\le48 Y-16c_0 E qg-28 c_0^2 Q .                 \tag{F.1}
\]
Indeed for any constant skew K the tangent field \(AK\nu\) has zero Gaussian divergence: \(\operatorname{div}_\gamma A=\nabla H-AX=0\), and \(\operatorname{tr}A^2 K=0\), with \(X=x-u\nu\). Thus \(E|\nabla g|^2=2E\nabla g\cdot A C_0\nu=2E\nabla g\cdot A C_0^\top\nu\). By Cauchy and \(A^2\preceq q\Pi\),
\[
 W+v_g\le4E|AC_0\nu|^2
 \le4Y-4v_g-8c_0E qg-4c_0^2 Q
\]
using \(Z=E q\nu\nu^\top\). Conversely
\(\mathscr D g=2[C_0:A^2-q(g+c_0)]\). Using \(|C_0:A^2|\le\sqrt q|\Pi C_0 A|\) (Frobenius norm), this implies
\[
 W\le v_g+2c_0 E qg+v_g+E|\Pi C_0 A|^2
 \le 2v_g+2c_0 E qg+Y-(W+v_g)/4,
\]
since \(E|\Pi C_0 A|^2=Y-E|AC_0^\top\nu|^2\). Multiply the first inequality by 7 and the second by 20 and add. This gives (F.1).

For the rest assume \(L\ge.10\) and suppose \(\rho=R/\Lambda\le.219\). Let \(D_0=1+\rho,\ \tau=.154,\ \sigma=B-.073b,\)
\[
 \Gamma=\frac{b^2\operatorname{tr}(C_0 S C_0^\top)}{\Lambda},\quad
 d=-\frac{b E qg}{\Lambda},\quad
 s=-\frac{b E(p-1)g}{\Lambda}.
\]
Then \(0\le\Gamma\le\tau D_0\) since \(S\preceq.70 F,\ b\,\operatorname{tr}(C_0 F C_0^\top)=\Lambda D_0\). Also
\[
 \begin{split}
 b^2Y/\Lambda &\le \tau(D_0-\Gamma),\\
 d&=\Gamma+B\rho-\Lambda D_0-b\,\operatorname{tr}(C\mathcal R)/\Lambda
 \le\Gamma+\sigma\rho-\Lambda D_0.
 \end{split}
\]
Use \(Z\preceq.70(F-bS)\) for the first, and \(Z=S-bCS+\mathcal R,\ CS=SC^\top\) and the lower bound on \(\operatorname{Sym} C\) for the second. We have \(B\le.22(.207)=.04554,\ \sigma\le.03094,\ \Lambda\ge.004\). Thus \(d<.19\) and (F.1) gives
\[
 b^2 W/\Lambda\le1.5\tau(D_0-\Gamma)+
      \Lambda D_0(d/2-.875D_0Q)\le1.5\tau(D_0-\Gamma).
\]

Ordinary stability now uses **the same** g. Indeed
\(\mathcal Q(1-p,g)=(d-2s)\Lambda/b,\ \mathcal Q(1-p)=\Lambda-2\operatorname{Var}p\)
by the drift of p. By Cauchy applied to the form and to ordinary covariance,
\[
 \begin{split}
 (2+\sqrt2)s
 &\le d+\sqrt{\frac{b^2\mathcal Q(g)}{\Lambda}}
             \sqrt{1-\frac{2\operatorname{Var}p}{\Lambda}}
         +\sqrt{\frac{b^2 Eg^2}{\Lambda}}
             \sqrt{\frac{2\operatorname{Var}p}{\Lambda}}\\
 &\le \Gamma+.03094\rho-.004D_0+\sqrt{1.5\tau(D_0-\Gamma)}.
 \end{split}
\]
The last right side increases in \(\Gamma\) up to \(\tau D_0\), then on that graph increases in \(D_0\). At \(D_0=1.219\) it gives \(s<.19850\). Also
\(b^2Eg^2/\Lambda\le\Gamma-\Lambda D_0^2<.184\), by scalar projection of \(C_0\nu\) onto the normal.

## 3. The mixed tilt

Use unchanged \(w=1-f,\ K=.23051,\ D=.32704\) of S98zze §2. Write
\(f=A_0(p-1)+r_f,\ A_0=(.182+K)/2=.206255,\ \eta=K-A_0=.024255\).
The same secant and tangent bound as there gives
\[
 Er_f^2\le\frac{\eta^2}2\Lambda+
  \eta(D-K)\frac{.7}{1.7}E(t-1.7^2)_+
 +\frac{(D-K+\eta)^2-\eta^2}{4(1.7)^2}E(t-1.7^2)_+^2
 <.000321\Lambda .
\]
Indeed \(|r_f|\le\eta|p-1|\) up to the cut, and above it \(r_f=\eta(p-1)+(D-K)(p-1.7)\). Use (E.2), \(\Lambda\ge.004\).

Return to (E.1) **before** estimating \(2b\operatorname{tr} C_0 P_w\) from above. This mixed price is \(-2b E f(g+c_0)\le-2b E f g\), since \(c_0\ge0\) and \(Ef\ge0\) by convexity. By §2 it is at most
\(2\Lambda(.206255(.19850)+\sqrt{.000321(.184)})\).
Hence the S98zze §2 calculation now gives
\[
 \rho\ge.3264-.0058-.154(.02681)-
       2(.206255(.19850)+\sqrt{.000321(.184)})>.21921,
\]
a contradiction.

## 4. Consequences

S98zzd §2 inverse tangent now gives
\(\operatorname{tr}(\mathcal K(Z)-S)\ge(1+.075b)^2R\).
At \(L\ge.10\), since \(B\le.04554\), the S98zze §3 comparison implies
\[
 L/T <[(1-.154)(1+.95446^2(1.015)^2(.219))]^{-1}<.981.
\]
B146 in the same range gives the gain factor \(\sqrt{1+.95446^2(1.015)^2(.219)}>1.0979\). If \(T\ge.316\), then \(L\le T\) also in the alternative \(L<.10\); the R176 row with upper ratio 1 gives the contradiction. No upper ratio improvement is assumed when \(L<.10\) and \(T\) is small.
