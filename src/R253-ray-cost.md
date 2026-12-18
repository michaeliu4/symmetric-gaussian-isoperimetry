# R253-ray-cost. The curvature fit and the signed shell pay the same excess

**Scope.** Use S-OPTION-12/13, T256a, T257 and their notation for actual T133 contact at \(0<b\le.15\). In particular \(1-y>.525\gamma D,\ y>.75,\ D<.310,\ t<.651,\ \gamma<.692,\ \lambda<.416,\ c/\epsilon<1.96,\ Y<1.885\), where \(c=\operatorname{tr}(N-F\Sigma^{-1}F)\), \(\epsilon=b^2 D,\ t=T/D,\ \lambda=\Lambda/\epsilon,\ \gamma=\Gamma/\epsilon\), and \(Y=\operatorname{Var}\Psi/\epsilon,\ \Psi=A+\theta\nu\nu^\top\). Only these initial bounds are taken from that numerical argument. We treat \(D>0,t>0\) as usual.

The new contraction uses a **single continuous dilation parameter** \(0\le z\le1\). Put
\[
 d_z=.16(1+z),\quad k_z=1+z,\quad
 t_z=.583+.073z,\quad \gamma_z=.555+.086z+.051z^2,\quad
 \lambda_z=.279+.071z+.066z^2 .
\]
Assume
\[
 (D,c/\epsilon,t,\gamma,\lambda)\le(d_z,k_z,t_z,\gamma_z,\lambda_z).
 \tag{253.1}
\]
This note shows \(c/\epsilon<k_z\) strictly for **every** such z. R254 addresses the remaining faces. Using the signed pressure covariance in the trace direction avoids a separate matrix-column test for this entry. All inequalities are scalar and uniform, not a subdivision in z.

## 1. Standard moments, needed to undo the centering

Use \(K_*=EK_{\rm ang}/\epsilon,\ w=t-K_*\in[0,.295],\ h=\operatorname{Cov}(q,s)/\epsilon\), with \(s=\sqrt q,\ m=E s,\ \theta=\mathrm{tr}A^3/q,\ r=E\theta/m\). Use \(\mathcal J\) from T246, \(J=\mathcal J(\theta)/\epsilon,\ v_0=EP^2/\epsilon\le\lambda/2\) where \(P=p-1\). By S-OPTION-12/13,
\[
 h\le\lambda+\sqrt{\lambda w/.977},\quad
 m^2\ge1-.0225[1+D(2\lambda+.295/.977)]>.96,\qquad
 |E\theta-a|\le bD H,\quad H=(t+.15\sqrt{\lambda J})/.977.
\]
Initially \(J\le2.066t\), so \(r\le .15(1+DH)/m<.198\). Since \(108/(9.7)^2+7r^2/3<1.26\), use T251 §1's second angular estimate with .15:
\[
 J\le(1.26t+.15h)[1/.90625+.198^2/(1.26\cdot.977)]
     \le J_z=.950+.19z.
\]
Indeed use \(\bar\lambda=.279+.137z\ge\lambda\) and
\(\sqrt{\lambda/2}\le.374+.092z\). Thus
\[
 \sqrt{\lambda J}\le q_z=.516+.185z,\qquad
 H\le H_z=.68+.10z,\qquad j=E(\theta-a)^2/\epsilon\le j_z=.65+.28z .
\]
Square for the first (or apply Young), then use
\(j\le(\sqrt{J/2}+.15(1+DH)\sqrt{\lambda/2})^2+DH^2\)
as in S-OPTION-13 (5); replacing \(\sqrt{J/2}\) by \(.690+.069z\) gives a convex upper polynomial with values below .640 and .912 at 0 and 1.

## 2. Cancel most of t against the trace

Let \(C=E\Psi,\ V=\Psi-pC,\ Y_p=E|V|^2/\epsilon,\ d_0=D/(1+D)\). Retain \(K_*\), not t, in the term \(1.611K_*\) of S-OPTION-13 §2. It gives
\[
 \begin{split}
 Y_p &\le 1.3055t+.12375j_z+.075\lambda+.01125(H_z+1.89)
             +.075\sqrt{\lambda w/.977}-.8055w,\\
 |C|^2&\le Z_0=1+.0225d_z(2H_z+j_z),\\
 |C-aI/(1+D)|^2&\le Z_1=.138+.7432(D-.16)+.0225d_z(.5H_z+j_z).
 \end{split}
\]
For the last line \(d_0<.25\), \(d_0\le .138+.7432(D-.16)\) by multiplication. The pressure-free part of that matrix-norm expansion is \(d_0+(a^2-ab)d_0^2\). As \(\operatorname{tr}V=\theta-pE\theta+bP\),
\[
 Y\le Y_p+v_0 Z_0+2\sqrt{v_0 Y_p Z_1}
       +\frac{2a}{1+D}\{E P(\theta-pE\theta)/\epsilon+bv_0\}.        \tag{253.2}
\]
Put \(X=y(\Xi+\Lambda-v)/D\), \(v=EP^2\); by T223.2,
\(X\le\sqrt{\gamma/2}\le .527+.062z\). The signed payment is
\[
 \frac{b m^2 E P(\theta-pE\theta)}\epsilon
 \le X-t+.042v_0+.1095\sqrt{(\lambda-2v_0)w}
                     +.15r\sqrt{v_0 w/1.954} .                     \tag{253.3}
\]
Indeed \(E P q(\theta-a)/(bD)=X-t\), and with \(u=s-m,\ H_1=m^2r+(s+m)(\theta-a)\),
\[
 E P q(\theta-a)=m^2 E P(\theta-pE\theta)+E P u H_1-m^2r E P(s-mp).
\]
Apply (257.1) with \(\eta=.042\) to the middle term, and the centered even Cauchy estimates of T257 to its correction and to \(E P(s-mp)\). This uses the same geometric identity as T257, not an additional stability payment.

Set \(\mu=1.29-.20z\) and \(\beta=\mu m^2(1+D)/(2y)\le1\), since \(\mu(1+d_z)\le1.4964\), \(y>.75\). Use (253.3) on fraction \(\beta\) of the cross term in (253.2) and ordinary
\(E P(\theta-pE\theta)/\epsilon\le\sqrt{\lambda J}/2\)
on the rest. This replaces the coefficient 1.3055 of t by \(1.3055-\mu\ge0\) in the linear terms. The costs are transparent:
\[
 \begin{split}
 \mu(.1095)\sqrt{(\lambda-2v_0)w}
    &\le (\lambda-2v_0)/2+.010w,\\
 .075\sqrt{\lambda w/.977}+\mu(.15)r\sqrt{v_0w/1.954}-.7955w
    &\le .062\sqrt w-.7955w<.0013.
 \end{split}
\]
Consequently \(Y_p\le A_z:=1.3055t_z+.12375j_z+.075\bar\lambda+.01125(H_z+1.89)+.0013\).
With \(2\sqrt{v_0Y_pZ_1}\le .94 Z_1+\bar\lambda A_z/1.88\), (253.2) now gives
\[
\begin{split}
 Y\le{}& A_z+\bar\lambda Z_0/2+.94 Z_1+\bar\lambda A_z/1.88\\
 &+.15(q_z+.15\bar\lambda)(1-.75D)-.15(.48)\mu q_z\\
 &+\mu(.527+.062z-t_z+.021\bar\lambda)\\
 <{}&1.261+.35z+.636(D-.16).
\end{split}                                                         \tag{253.4}
\]
Here \(\beta\ge .48\mu(1+D)\), \(1/(1+D)\le1-.75D\); the two \(q_z\) terms replace one product with nonnegative multiplier. For the last bound put \(D=.16\) in the upper expression: it is convex in z by expansion, with endpoints below 1.260 and 1.596. The D slope is \(.94(.7432)-.1125(q_z+.15\bar\lambda)\), differing from .636 by at most \(.0003+.024z\). Use \(|D-.16|\le.16\).

## 3. No active c face

Take \(g=.496,\ e=.0225k_z\), so \(U\succeq gbI\) from the S-OPTION-13 floor test with \(L\le.13\). As in R251,
\[
 \gamma\ge g-1.504e+\delta>.428,\qquad
 \delta\ge \frac{(g-e)^2D}{1-g-(g+.525\gamma)D}
 \ \ge\ .089+.636(D-.16)-.025 z .
\]
For the last inequality bound the fraction below by
\((.4735^2-.0214z)D/(.504-.719D)\).
The constant part dominates the indicated line by completing the square; the z loss is \(<.025z\) since \(D\le.310\). Thus \(R/\epsilon=\gamma-\lambda\ge.272+.636(D-.16)-.196z\).

In (246.2) one can take \(b\|F^{-1}+b(I-N)^{-1}\|\le 2.07\), since \(3-Q\le2+.0225(1+.13)\), \(1-\|N\|>.548\). A hypothetical \(c/\epsilon=k_z\) would give
\[
 Y\ge (1-2.07 e d_z)k_z+R/\epsilon
 \ge .992+.947z+.272+.636(D-.16)-.196z,
\]
using the endpoints for the concave cubic. This contradicts (253.4), as claimed.