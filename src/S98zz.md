# S98zz. Tangent variance and the tilted signed comparison give rank at most 119

**Scope.** At a hypothetical positive maximizing paired-hazard contact T133 with \(b\ge .15\), the actual essential rank is
\[
                                  \boxed{\quad n\le119.\quad}
\]
Use the compact convex dimension-free winner and its ordinary and free-line stability hypotheses as in R159/V130. No individual rank, angular mesh, small-defect theorem B129, or curvature cap is needed. This does not by itself exclude contacts.

The main point is to discard the normal slot of the completed shape tensor **before** applying a shifted cubic. In each deterministic direction the tangent law can be centered separately. The resulting variance costs only the centered angular fluctuation; no commutation hypothesis on the mean shape and mean normal matrices enters. In the reverse estimate the radial loss must be kept coupled to the same angular budget.

## 1. Angular and radial charges

Suppose \(n\ge120,\ d=n-1\). R27 forces
\[
 .15\le b\le2/11<.182 .
\]
Use S98zx–zy notation:
\[
 \begin{gathered}
 A=d\nu,\ \Pi=I-\nu\nu^\top,\ H=u-b,\ q=|A|^2=s^2,\ \theta=\operatorname{tr}(A^3)/q,\ m=Es,\ Q=Eq,\\
 a=1/Eu,\ y=a/b\in[1/2,1],\ B=ab,\ \Lambda=1-B-Q=b^2L,\ 
 T=E\operatorname{tr}A(A-a\Pi)^2/b,\\
 V_A=E|A-a\Pi|^2,\ D_*=V_A+\Lambda=da^2-1+B,\quad
 \kappa=EK/b^2,\ R=T-\kappa,\ D=.62\kappa-EG/b^2,\ G=|A^2-\theta A|^2 .
 \end{gathered}
\]
Here K and the centered form J are from V117, \(j=J(\theta,\theta)/b^2\); \(R,D\ge0\). Use R161 and V130:
\[
 da^2<1.33,\quad T<.380,\quad m>.963,\quad E\theta^2/b^2<2.07,\quad
 Z=EA^2\preceq .73M,\ M=EA,\quad L\le1.174T<.451 .
\]
In fact (159.4) yields \(L\le1.16T\), since \(1/[(1-.182^4)(1-.73\cdot.182)]<1.16\). Thus
\[
 B\le(2+b^2L)/(n+1)<.01666,\quad a<.111,\quad X:=1-Q<.032
\]
by the S80 trace (for a, use \(a\le(2/b+.451 b)/121\) at \(b=.15\)). Also, with \(S=E\nu\nu^\top,\ P=I-S\),
\[
 M\succeq b(I-XS)/(2+X)\succeq gb P,\qquad g=.492 .
\]
Indeed S80 gives \((2+X)F^2\succeq b(F+FS+SF)\) for \(F=M+bS\succ0\); invert the positive Lyapunov map \(D'\mapsto FD'+D'F\) (its inverse is integration of \(e^{-tF}(\cdot)e^{-tF}\)). Subtract \(bS\).

Put \(r=\sqrt{R/T}\in[0,1]\) (take r zero if T vanishes). The calculations of S98zx §1, keeping the quadratic before its final completion, give
\[
 \begin{aligned}
 j&\le(.780+.683 r^2+.286r)T+2.575 D,\\
 D_*&\ge (f+.72r^2-.081r)T,\qquad D_*\ge fT,\quad f=1.53-2.40 b-1.83 b^2 .
 \end{aligned}                                                       \tag{zz.1}
\]
Indeed \((.3875-.683\cdot.182/1.632)/.4>.72\) and \(.286\cdot.182/(1.632\cdot.4)<.081\). For the radial cost, \(t=\sqrt{1-B}\),
\[
 H_*=E(s-t)^2(s+t)/b^2\le(1.16+1.10r)T,\qquad
 v=\operatorname{Var}s/b^2\le 2.215T
\]
by V130 §1 with \(l=1.16,\ \lambda=1.10\) there.

## 2. The deterministic tangent variance

Let \(\mathcal B=A+\theta\nu\nu^\top,\ C=E\mathcal B,\ V=E|\mathcal B-C|^2/b^2,\ j_B=J(\mathcal B,\mathcal B)/b^2\), summed over ambient entries. We claim
\[
                                V\le3.68T.                             \tag{zz.2}
\]
Indeed \( |C|^2\le Q+2.07b^2\le1+1.57b^2<1.053,\ \operatorname{tr}C/n\le\sqrt{1.053/120}<.094\). Since \(H\theta\ge q\), Cauchy gives \(E\theta\ge am^2\), hence \(a\operatorname{tr} C\ge1-b^2/(4m^2)>.991\). Consequently
\[
                        |C^\circ|^2<1.053-.991^2/(1.33+.111^2)<.568^2 .
\]
Substitute (zz.1) and \(D\le.62(1-r^2)T\) in (161.2). This gives
\[
 j\le2.4T,\quad j_B\le 3.401T+.017 V
\]
(the respective leading coefficients are bounded by \(2.3765+.286r-.9135r^2\) and \(3.3765+.286r-.9135r^2\)). Thus
\[
 2V\le j_B+1.053\cdot1.16T+
        1.136\sqrt{1.16T j_B}+.188(.182\cdot1.16+\sqrt{1.16\cdot2.4})T.
\]
This forces (zz.2): at \(V=3.68T\) the upper right side is below \(7.316T\) if \(T>0\), and its slope in V is below .024 thereafter. The zero case is immediate.

## 3. Cubic compression at twice the mean inverse support

In a fixed eigenbasis \(e_i\) of C take the tangent law of \(Y=A/b\) in direction \(e_i\) as in T157 §1, weighting the principal slots by their squared overlap with \(e_i\) and averaging; omit the normal slot. Its mass is \(P_{ii}>0\), and its conditional mean is \(\mu_i=M_{ii}/(b P_{ii})\ge g\). Write \(\langle\cdot\rangle\) for summation over these unnormalized laws times \(b^2\), and \(\mu\) for the within-law mean. By scalar least squares,
\[
 \langle(Y-\mu)^2\rangle\le E|A-\Pi C|^2\le E|\mathcal B-C|^2\le3.68 b^2T.
\]
For \(\Phi(Y)=(Y-g)(Y-2y)^2\), the remainder after the constant and linear terms at \(\mu\) is
\[
 (Y-\mu)^2(Y+2\mu-4y-g)\ge -(4y-g)(Y-\mu)^2 .
\]
The constant is nonnegative and the linear term integrates to zero. But
\(\langle 1\rangle=db^2,\ \langle Y\rangle=1/y-b^2,\ \langle Y^2\rangle=Q,\ \langle Y(Y-y)^2\rangle=T\). Therefore
\[
 \begin{aligned}
 -(4y-g)\,3.68 b^2 T
 &\le\langle\Phi(Y)\rangle=T-4gD_*+(2y+g)\Lambda+(1-B)(y-g),\\
 4gD_*&\le1.256T+(1-B)(y-g),
 \end{aligned}
\]
using \(1+.01666(4\cdot3.68+2\cdot1.16)-.15^2g(3.68-1.16)=1.25599\).

Here and below use the following two intervals \([b_0,U]\), with U only a strip endpoint:
\[
\begin{array}{cc|ccccc}
 b_0&U& f_0&c_0&y_0&\bar D&\delta_0\\\hline
 .150&.156&1.111&1.181&.669&.210&.309\\
 .156&.182&1.032&1.316&.639&.194&.331
\end{array}
\]
Indeed \(f\ge f_0\) and \(c_0>(1-b_0^2/2)/(4g-1.256/f_0)\). Thus
\[
 119 b_0^2 y^2-1+b_0^2/2\le D_*\le c_0(y-g).
\]
The left side already exceeds the right at \(y_0\), with larger derivative thereafter. Hence \(y<y_0,\ D_*<\bar D,\ T<.191\). From V130 §3,
\[
 h:=E(s-1)^2(s+1)/b^2= H_*+y[1-m+\Lambda/(1+t)]
 \le(1.16+1.10 r)T+.018 ,
\]
since \(1-m=(B+b^2(L+v))/(1+m)\), \(v\le2.215T,\ t>.979\).

## 4. The tilted comparison contradicts the two bounds

Denote the T133 reference reciprocal radius by x. As in R155 §2, from \(1<b\sqrt k\le 1+.413/k\) for the **knot index** k (S98s),
\[
 1>x/b>\frac1{(1+.413 U^2)(\sqrt{1+U^4/4}+U^2/2)} .
\]
Indeed \(R_k(\tau)>\sqrt k\) and the upper pressure bound on \(R_{k+1}(\tau)-k/R_{k+1}(\tau)\) is b. The lower estimates exceed \(.978,.970\) respectively. Therefore \(\delta=x/b-y\in[\delta_0,.5]\).

For the projected price in S98zy apply Young twice, then (zz.1):
\[
 \begin{aligned}
 \sqrt{(EG/b^2)V_A}+(b/2)\sqrt{Lj}
 &\le .36 D_*+(.62\kappa-D)/1.44+.204 b L+b j/3.264\\
 &\le .36\bar D+P(r) T,\quad
 P(r)=.431+.479 U+.088 U r-.39r^2 .
 \end{aligned}
\]
This uses \(.62/1.44-.683\cdot.182/3.264>.39\) and the negative D coefficient. By (zy.2), for some \(\nu\in[0,.19]\) we must have
\[
 \delta_0[(1-U^2).117+b_0(.148-.14\delta_0)]
 \le .117\left[\nu T+(1-\nu)(.36\bar D+P(r)T)/.983\right]
 +U[.222\cdot1.16T+.272((1.16+1.10r)T+.018)] .
\]
Indeed the left side before rounding increases in \(\delta\in[0,.5]\); the coefficient of \(f_1\) on the left exceeds .29, while that on the right is below .22, so replacing \(f_1\) by .117 is safe.

Finally substitute \(T\le\bar D/C(r)\) from (zz.1), where \(C(r)=f_0+.72r^2-.081r>1\), and multiply by \(C(r)\). The resulting **left minus right** is
\[
 \begin{split}
 &[\delta_0((1-U^2).117+b_0(.148-.14\delta_0))
 -.117(1-\nu).36\bar D/.983-U\cdot.272\cdot.018] C(r)\\
 &\hspace{8mm}-\bar D[.117\{\nu+(1-\nu)P(r)/.983\}
                  +U(.222\cdot1.16+.272(1.16+1.10r))].
 \end{split}
\]
For clarity, the following are lower bounds on its three coefficients in increasing powers of r by direct substitution:
\[
\begin{array}{cc|rrr}
 b_0&\nu&1&r&r^2\\\hline
 .150&0&.00232&-.01261&.03161\\
 .150&.19&.00195&-.01268&.03099\\
 .156&0&.00236&-.01365&.03311\\
 .156&.19&.00195&-.01371&.03254
\end{array}
\]
Each row has negative discriminant, and the exact polynomial depends affinely on \(\nu\). This contradiction proves \(n\le119\).
