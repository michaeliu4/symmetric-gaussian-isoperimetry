# S98zzc. A shifted Neumann covariance and a physical-width lift

**Scope.** For any hypothetical T133 positive maximizing paired-hazard contact with
\(b\in[.20,.22]\) and essential rank \(n\ge70\), the odd Gaussian surface drift spectrum, ordered with multiplicity, satisfies
\[
                  \boxed{\quad\lambda_n<1,\qquad \lambda_{n+1}>1.06.\quad}
\]
This uses the compact convex dimension-free winning core, including the spare-line odd test. The methods of §§2–3 are not tied to this pressure range. This is a spectral necessary condition, not a pressure or rank exclusion.

The mechanism consists of two choices. On a whole low odd spectral cluster, put a **resolvent before the coordinate projection**. The resulting Neumann covariance inequality needs no previous positive gap and remains sharp when coordinate eigenvalues cluster. In the reciprocal lift the normal power is instead chosen at a fixed physical length scale, and its boundary data carry only a half power of the support. A logarithmic support identity keeps the loss bounded even away from an almost-round shell.

## 1. Pressure and shell inputs

Use S98zzb, R165, S98zj and S98zq. Reserve \(d=n-1\) for the hypersurface dimension, \(P_*,v_*\) for perimeter and mass, E for Gaussian boundary probability, \(A=d\nu,\ q=|A|^2,\ u=x\cdot\nu,\ X=x-u\nu\). Put
\[
 a=1/Eu,\quad p=au,\quad B=ab,\quad\epsilon=a^2,\quad
 \delta=\epsilon d,\quad T=\epsilon|x|^2,\quad
 D=\delta+Bp-T,\quad h=|\nabla\log p|^2,\quad
 Y=X\cdot\nabla\log p .
\]
Here T, h, and \(\delta\) are **local notation**, not the quantities denoted by these letters in S98zzb. Write \(T_0=E\operatorname{tr} A(A-a\Pi)^2/b,\ \Lambda=1-B-Eq=b^2 L_0\) and \(y=a/b,\ D_*=\delta-1+B\). We need
\[
 B<.0286,\quad .013<\epsilon<.019,\quad a<.138,\quad
 .971<\delta<1.30,\quad \Lambda<.015.                              \tag{C.1}
\]
Here are the arithmetic changes to S98zzb §§1–3 for these bounds. We have \(70\le n\le74\) by S98zzb. Using \(L_0<.557\) in the S80 trace gives \(B\le(2+.22^2\cdot.557)/71<.0286\), \(a<.143\). Use the single range \([.20,.22]\), \(B_+=.0286,\ l=1.233,\ \mu_+=.35,\lambda_{\rm aux}=1.14\) in the §1 raw expression to give \(D_*\ge .999T_0\): its three coefficients exceed \(1.02816,-.37506,1.22893\).

In S98zzb §2 now use \(|C_A^\circ|<.635,\ \operatorname{tr} C_A/n<.125\), following from \(1.089-.986^2/(1.394+.143^2)<.635^2\). The scalar check at \(V=4.10T_0\) uses \(j_B\le3.45T_0+.0286V\), yielding right side \(<8.076T_0\), slope \(<.04\) thereafter. Thus use the same tangent variance constant \(4.10\), but \(g=.486<1/(2+.0286+.22^2\cdot.557)\). With \(c=2.9\), S98zzb §3 gives
\[
 69\cdot.04 y^2-.98\le D_*\le1.521(y-.486)
\]
since \(1+.0286(3.8l+5.8\cdot4.10)-.04g(4.10-l)<1.759\) and
\(1.9^2\cdot.98/(2.9^2g-1.759/.999)<1.521\).
At \(y=.68\) the lower endpoint exceeds the upper, with larger derivative thereafter. Consequently \(D_*<.296\), and
\[
 \Lambda\le \frac{1.233}{.999}b^2D_*
 \le\frac{1.233}{.999}\frac{D_*(1+D_*)}{69y^2}<.015.
\]
For the final comparison insert \(D_*=1.521(y-.486)\) and use monotonicity to .68 (differentiate). This proves (C.1) since \(69\le d\le73\).

Put \(F=Ex\nu^\top=M+bS,\ M=EA,\ S=E\nu\nu^\top,\ Z=EA^2\). By T125, \(Z\succeq S-b SF^{-1}S\), while R165 gives \(Z\preceq .85 M,\ Z\prec .268 I\). On a generalized eigenvector \(S e=rF e\), positivity of M gives \(1-br>0\), so \(r(1-br)\le.85(1-br)\). Therefore
\[
 S\preceq .85F,\qquad S\preceq Z/(1-.85b)\prec.33 I .
\]
By \(E xx^\top=I-S+bF\), the body contains a ball of radius \(\sqrt{.67}\) (each coordinate maximum is at least its root mean square). In particular \(b/(2u)<.135\). Also, for \(c=.38\),
\[
 E(\nu-cx)^{\otimes2}=c^2 I+(1-c^2)S-(2c-bc^2)F\preceq c^2 I.         \tag{C.2}
\]

## 2. The resolvent preceding the coordinate test

Let \(L=-\mathscr D\) be positive surface drift, \(\mathscr D=\Delta_\Sigma-X\cdot\nabla\). We have \(\lambda_n<1\) by the x test, since \(Lx=x-b\nu\) and \(F\succ0\). Suppose the first \(n+1\) odd eigenvalues are at most \(\lambda=1.06\). Work on their span, and put \(C=1.5-L\succeq t I,\ t=.44\). The Neumann covariance bilinear form K of S98zj is
\[
 K(f,g)=P_*^{-1}\int_{\rm body}\nabla w_f\cdot\nabla w_g\,d\gamma_n=E f w_g,
\]
where \(w_f\) is the odd bulk Gaussian harmonic extension of Neumann data f. The Reilly estimate (zj.2), applied on this span, is
\[
 K(Cf,f)+K(f,Cf)\le b E f^2 + 2(P_*/v_*)|E xf|^2.
\]
Set \(v=.5+bc\). Choose \(Ef^2=1\) in this span such that
\[
 E x(C+v)^{-1} f=0,
\]
only n linear conditions. Write \(f_s=e^{-sC}f,\ Z_s=E xf_s,\ R_s=E(\nu-cx) f_s\). The coordinate drift gives \(Z_s'+v Z_s=-bR_s\), while \(\int_0^\infty e^{-vs} Z_s\,ds=0\). The exact solution is
\[
 Z_s=b\int_s^\infty e^{-v(r-s)} R_r\,dr
      - 2b v \int_0^s e^{-v(s-r)}
              \int_r^\infty e^{-v(u-r)}R_u\,du\,dr .                 \tag{C.3}
\]
Indeed set \(W_s=b\int_s^\infty e^{-v(r-s)}R_r\,dr,\ V_s=\int_0^s e^{-v(s-r)}W_r\,dr\). Then \(W_s'=vW_s-bR_s,\ V_s'=W_s-vV_s\). Hence \(W_s-2vV_s\) satisfies both conditions; the only possible difference is a multiple of \(e^{-vs}\). Moreover
\[
 \int_0^\infty|Z_s|^2ds=\int_0^\infty |W_s|^2ds
 \le\frac{b^2 c^2}{2t(v+t)^2},
\]
because \(|W_s|^2-|W_s-2vV_s|^2=2v(|V_s|^2)'\), and (C.2) gives \(|R_s|\le c e^{-st}\). Apply Reilly to \(f_s\), integrate in s, and use \(P_*/v_*<1.13\), as \(v_*>1/2,\ P_*<1/\sqrt\pi\). Thus
\[
 K(f,f)\le\frac{b}{2t}+\frac{P_*}{v_*}\frac{b^2 c^2}{t(v+t)^2}
   <.268                                                    \tag{C.4}
\]
by \(v\ge.576,\ b\le.22\).

## 3. The support half-density and its gradient

Write \([g]=Eg f^2\) for this selected f. As in S98zu, the Brendle entropy input gives
\[
 \|f\|_r^2\le \exp(.372(1-2/r))(r-1)^{1.06},\qquad
 \|f\|_4^2<3.86,\quad\|f\|_{16}^2<24.45 .
\]
Indeed \(\log(\sqrt{2\pi}P_*)+b^2/2<.372\), and the entropy interpolation applies to this whole spectral span. For arithmetic one can use Taylor through 20 terms for the exponential with twice the first omitted term, then compare fiftieth powers.

By the support drift,
\[
 \mathscr D\log p=1-q-B/p-h .
\]
Thus \(Eh\le\Lambda\). Even stability at centered \(\log p\) yields \(\operatorname{Var}\log p\le\Lambda\), and at \(1-p\) it gives \(\operatorname{Var}p\le\Lambda/2\) as usual. For any two positive numbers
\[
 (\sqrt p-\sqrt{p'})^2
     \le(p-p')(\log p-\log p')/4
\]
by Cauchy on the derivative integral. Average over independent copies: \(\operatorname{Var}\sqrt p\le\operatorname{Cov}(p,\log p)/4\le\Lambda/\sqrt{32}<.002652\). Hence
\[
 [\sqrt p]\ge\sqrt{1-.002652}-\sqrt{.002652(3.86^2-1)}>.806,
 \qquad [p]>.649.                                         \tag{C.5}
\]

We also need \([Th]<3.15\). First \(\|T\|_{28}<1.862\). In fact
\(\mathscr D T=2D,\ |\nabla T|^2=4\epsilon(T-p^2)\), and \(p\le\sqrt T\). For \(j=0,\ldots,27\), pair with \(T^j\) and use Cauchy to find
\[
 z_j:=ET^{j+1}/ET^j\le1.30+.038j+.03\sqrt{z_j},
 \qquad z_j\le1.30+.038j+.03\sqrt{1.30+.038\cdot27}+.001.
\]
Apply arithmetic-geometric means. By convexity \(0\preceq A\preceq uI\), so
\(h=|AX|^2/u^2\le Y\le|X|^2\le T/\epsilon\). Hölder with \(1/8+5/6+1/24=1\) therefore gives
\[
 [Th]\le\|f\|_{16}^2(Eh)^{5/6}\epsilon^{-1/6}(ET^{28})^{1/24}
 <24.45\cdot .015^{5/6}\cdot .013^{-1/6}\cdot1.862^{7/6}<3.15 .       \tag{C.6}
\]

## 4. Reciprocal estimate with fixed physical width

Use the S98zq §1 lift of boundary data \(g=\sqrt p f\), taking \(m=d-1-2\tau=5/a-1\), so \(\tau_*:=2\epsilon\tau=\delta-5a\). Thus the radial weight is \(r^{m-1}\), whose mean distance \(1/(m+1)=a/5\) below radius fraction one corresponds to order-one physical distance. Green and Cauchy give \([\sqrt p]^2/K(f,f)\) at most the energy of the lift \(r^{-\tau}e^{-(1-r^2)|x|^2/4}g(x)\) at \(rx\), with the same normalization as K. Origin cutoffs cost \(O(r^m)\) as in S98zq. The radial computation there, without estimating its remainder, gives
\[
 \begin{aligned}
 (5-a)\frac{[\sqrt p]^2}{K(f,f)}
 &\le E\frac T p|\nabla(\sqrt p f)|^2
   +\left[T-p^2+\frac{(5+bp)^2}4-\frac{D^2}{4\epsilon}
       -\frac{T-\delta+5a}2 Y+p^2 F\right],\\
 F&=\frac{\delta-5a}{5a+\epsilon}-\frac T{5a+3\epsilon}
   \le-.86+\frac D{5a+3\epsilon}.
 \end{aligned}                                                       \tag{C.7}
\]
For the last bound use \(-5/(5+a)+2\delta/[(5+a)(5+3a)]\le-.86\). To verify the formula, after the common scaling \(a^3/\epsilon\) in S98zq, replace \(1/2\) there by \(5a\), and replace \(g^2/p\) by \(f^2\) rather than \(pf^2\) in each radial term.

Put \(P_f=ET f Lf\). Integrating the angular derivative exactly gives
\[
 E\frac T p|\nabla(\sqrt p f)|^2=P_f+
 \left[D-\epsilon Y+\frac T2(q-1+B/p)+\frac34 T h\right].
\]
Indeed the cross term after expansion pairs \(\nabla f^2\) with \(T\nabla\log p/2\). Odd stability at \(\sqrt T f\) gives
\([qT]\le P_f+\epsilon\), since \(|\nabla\sqrt T|^2\le\epsilon\). Also
\[
 P_f\le\lambda[T]+\frac{\lambda}{4\delta}[(T-\delta)^2].
\]
For this put \(j=(\lambda-L)f\), so \(\|j\|_2^2\le\lambda E f j\), and complete a square against \(-E(T-\delta) f j\).

Since \(B/(2p)<.135\), the resulting coefficient on \([T]\) can be raised to \(C_*=1.23\). The error from \(1.5P_f\) is at most \(.82[D^2+B^2p^2]\) by (C.1). Write \(T=\delta+Bp-D\), and collect the radial powers. The right side in (C.7) is at most
\[
 2.23\delta+6.26+
 [ .615p-1.84p^2+\tfrac34 T h+\mathcal R ],
\quad
 \mathcal R=-\frac{.93D^2}{4\epsilon}
 +D\left(\frac{p^2}{5a+3\epsilon}-C_*\right)
 +\left(\frac{D-5a-Bp}2-\epsilon\right)Y .
\]
Here \((1+C_*)B+5b/2<.615\) and \(-1.86+.82 B^2+b^2/4<-1.84\).

We have the pointwise bound \(\mathcal R\le .04+.092 T h\).
When \(D\le0\) this follows by dropping the Y term and completing a square at cost \(\epsilon C_*^2/.93<.031\). When \(D\ge0\), necessarily \(p^2\le T\le1.30+.03\sqrt T<1.34\). Thus the middle coefficient is between \(-C_*\) and \(C_*\), so the same argument applies through \(D=5a\). For \(D>5a\), use
\[
 T<.77,\quad \frac{p^2}{5a+3\epsilon}-C_*<.04,\quad
 1-\frac{5a}{D}\le 1-\frac{5\sqrt{.013}}{1.34}<.575.
\]
Spend \(.03D^2/(4\epsilon)\) on \(.04D\) at cost below .002 and the remaining \(.90D^2/(4\epsilon)\) on \(.575DY/2\) at cost
\(.575^2\epsilon Y^2/3.60\le .092 T h\) by Cauchy. This proves the bound in all cases.

Finally (C.5–6) and Jensen on the concave quadratic in p bound the right side of (C.7) by
\[
 2.23\cdot1.30+6.30+.615\cdot.649-1.84\cdot.649^2+.842\cdot3.15<11.48 .
\]
The left side, by (C.4–5), exceeds \(4.862\cdot.806^2/.268>11.78\), the required contradiction. This proves the odd gap.

**Internal audit.** Rank independently checked the shifted covariance, half-density lift and scalar thresholds. The coordinator cross-checked the spectral-span signs and constants. This remains a necessary spectral condition, not an independent pressure exclusion.
