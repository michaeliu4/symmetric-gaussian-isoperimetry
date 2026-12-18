# R277. A free normal column and one reciprocal bridge

**Optional simplification, not a new threshold.** Use S30, R272 and T270's last conclusions for a positive smooth ordinary core, with the notation of S32. Thus
\[
 .22\le b\le B=.25,\qquad 0<D\le.24,\quad \gamma\le.61,\quad \lambda\le.31,\quad k=\kappa\le.46,
\quad \max(.78,.951-.827D)\le y=a/b\le 1-.575\gamma D.
\]
Write \(g=.49,\ z=\sqrt D,\ \epsilon=b^2 D,\ p=1+P,\ v=EP^2,\ v_0=v/\epsilon\le\lambda/2,\ U=\Sigma^{-1/2}F\Sigma^{-1/2},\ C=N-F\Sigma^{-1}F,\ c=\mathrm{tr}C=k\epsilon,\ J=NF^{-1},\ G=J-aI,\ H=G^\top G,\ \Delta=E(A/p)-EA\).
As in G312 use \(R=\gamma-g+1.51 b^2 k\ge r=I((x-gb)(x-a)^2)/(bD)\ge0\), \(I(f)=\mathrm{tr}\,\Sigma f(U)\). Then
\[
 \boxed{\qquad \frac{H:\Delta}{bDz}<
 \begin{cases}
 .01788+.0461R+.00724D &\text{always (A)},\\
 .01284+.034R+.00525z &D\le.12,\ R\le.10\ \text{(B)}.
 \end{cases}\qquad}
\]
This replaces T272 and T271b **at their uses with R in place of r** (not a claim of the stronger r prices). Use A first for the S32 normal fit; it requires no such fit. B then uses S32's second line. G312's uses of the reciprocal bound with R, S32, R276, S33 and G314 retain their coefficients. There is no T265, T267 or T271 premise.

### 1. Fit a different normal column

With \(\Pi=I-\nu\nu^\top\), a deterministic tangential fit \(U\Pi\) need not dictate the normal column of the reciprocal square. Set
\[
 W=A/p-U+J\nu\nu^\top,\quad V=U-.35aI,\quad
 \mathcal E=E|A-U\Pi|^2,\quad
 T=\mathrm{Sym}(HJ)=G^\top(\mathrm{Sym}\,J)G\succeq0 .
\]
Here \(GJ=JG\); accretivity also follows from the bounds in §2. Write \(\mathfrak b=ab,\ Q=E|A|^2,\ \Psi=E(|A|^2/p^2),\ \delta=E(1/p)-1\). Then \(\mathrm{tr}\Delta=-b\delta\), and
\[
 E|W|^2=\Psi-Q+\mathcal E+E|(J-U)\nu|^2-2U:\Delta,
 \qquad \Delta=-E(PW)+J E(P\nu\nu^\top).
\]
Use the first identity for \(2\sigma V:\Delta\), the second for \((H-2\sigma V):\Delta\), then complete the square in W. For \(\sigma=.028z\) this gives
\[
\begin{split}
H:\Delta\le{}&\sigma[\Psi-Q+.70\mathfrak b\delta+\mathcal E+E|(J-U)\nu|^2+v|V|^2]
  +v |H|^2/(4\sigma)-v\,\mathrm{tr}(HU)+.35a v\,\mathrm{tr}H\\
 &+E(P\nu^\top T\nu)-2\sigma E(P\langle V\nu,J\nu\rangle).
\end{split}                                                        \tag{277.1}
\]
In particular the first covariance now involves a positive matrix **without** a commutator estimate. For \(f=\nu^\top T\nu,\ f_1=\min(f/p,\|T\|)\), V272 §1's normal fourth moment gives \(Ef_1^2\le3(Ef)^2\) by diagonalization and Minkowski. Also \(Ef_1\ge(1-\sqrt{3v})Ef\) since \(f-f_1\le P_+f/p\). Pointwise \(Pf\le P f_1+P^2\|T\|\) (on \(P\le0\) use \(f_1-f\le -P f/p\) if unclipped, or \(f\ge p\|T\|\) if clipped). Since \(3-(1-\sqrt{3v})^2<1.47^2\), centering yields
\[
 E(Pf)-v\,\mathrm{tr}(HU)
 \le 1.47\sqrt v\,Ef+v\|G\|^2\|J-U\|_1,                         \tag{277.2}
\]
where the last norm is trace norm, using \(\|T\|\le\mathrm{tr}T\).

### 2. Basic bounds

In pairs give A then B. Put \(D_*=(.24,.12),\ y_*=(.78,.85),\ \gamma_*=(.61,.59),\ h=(.153,.120),\ \rho=B+h,\ m=(.183,.158),\ K=1.07,\ t_*=1.016,\ \beta=2.071,\ e=.02875\).
Use the elementary geometry of S32 §1 **before** its odd or reciprocal estimates:
\[
 gbI\preceq U\preceq(a+h)I,\qquad
 \|\Sigma^{-1}\|\le K,\quad \|\Sigma\|\le t_*,\quad b\|F^{-1}\|\le\beta,\qquad
 c\le e D,\quad \|N\|\le t_*\rho^2+c<.172 .
\]
A uses R272 §1 at zero parameter; B uses the same top-atom translation by \(.45ah_{\rm actual}\) as S32. We have \(\|G\|\le m\) by R272 on A and the following trace bound on B.

Put \(S=\sqrt\Sigma,\ L=F\Sigma^{-1}=SUS^{-1},\ J_0=S^{-1}CS^{-1}\). Solving the Sylvester equation for \([S,U]\) using \([S^{-2},U]=[J_0,U]\) gives
\[
 \|L-U\|\le t_* K\rho c/4<.11c,\qquad
 \|L-U\|_1\le(t_*K)^{3/2}(.2805)c/2<.162c
\]
(non-strict if \(c=0\)). Indeed use \([S^2,U]=-S^2[J_0,U]S^2\), multiply by \(S^{-1}\) on the right before solving for \(L-U\), and use the Sylvester inverse norm \(\sqrt K/2\) for either norm. For the sharper operator factor, bound the integral \(\int_0^\infty e^{-sS}S^2[J_0,U]Se^{-sS}\,ds\) bilinearly by Cauchy: the two squared integrals cost \(\|S\|^3/2,\|S\|/2\). The operator bound uses \(\|[J_0,U]\|\le Kc\rho/2\) by centering both positive operators at their midpoints; the trace bound uses \(\mathrm{diam}\,U\le.2805\) and \(\mathrm{tr}J_0\le Kc\). Thus
\[
 \|J-U\|_1\le(.162e+\beta B(.46))D<.243D,\qquad
 |\mathrm{skew}\,G|\le[.162+(\beta/.22-1/(t_*\rho))/\sqrt8]eD<.076D.
\]
Here \(J=L+CF^{-1}\), and the skew Hilbert–Schmidt bound on the last term follows by rank-one decomposition of C and the interval variance bound for \(F^{-1}\). In particular \(\mathrm{Sym}\,J\succ0\); on B \(\|G\|\le.1275+.243D<.158\).
By V272 §2
\[
 \mathcal E\le (k+\gamma-\lambda)\epsilon,\qquad
 |V|^2\le 1+\rho h+e\rho^2-.7/t_*+.35^2(1+D)\le.530.
\]
Indeed the positive cost in \(\mathcal E\) is at most \((1+B\rho)(.162c)^2\) and the negative term is \(-b\,\mathrm{tr}(CF^{-1}C)\); to absorb the former use the **Hilbert–Schmidt** Sylvester bound \(|[S,U]|\le t_*^{3/2}K(.2805)|C|/2<.162|C|\) in place of \(.162c\), and \(b/\|F\|\ge.22/(t_*\rho)\). For V use \(a\,\mathrm{tr}U\ge1/t_*\) and \(a^2(d+1)\le1+D\).
Also \(F^{-1}NF^{-1}=\Sigma^{-1}+F^{-1}CF^{-1}\), so
\[
 E|(J-U)\nu|^2\le(\sqrt{K+\beta^2(.46)D_*}+.11\sqrt{.172})^2c^2\le.048cD\le.048D\epsilon .
\]
Finally use the V271 proof with the added trace term. Completing its square in \(\delta\), for \(j=1+D-\mathfrak b\),
\[
 \Psi-Q+.70\mathfrak b\delta\le
 \Lambda-\left[\frac3j-\frac{(2-2.30\mathfrak b+6\mathfrak b/j)^2}8\right]v
 \le \Lambda-q_*v,\qquad q_*=(1.94,2.21).
\]
The bracket decreases with D and increases with \(\mathfrak b\) at fixed D by differentiation; at \(D_*,.22^2y_*\) it is \(1.94324\ldots,2.21137\ldots\).

### 3. The normal law

Define \(W_N=F^{-1/2}NF^{-1/2}\), orthogonally similar to \(U+U^{-1/2}J_0U^{-1/2}\) via \(F^{-1/2}S U^{1/2}\). Its spectrum is in \([gb,a+l]\), \(l=(.176,.133)\); write \(w=B+l\). Indeed \(x+Kc/x\) is convex on \([gb,a+h]\), the right correction is at most \(KeD_*/(.22 y_*+h)\), and the whole left value is at most \(.1225+KeD_*/(.49\cdot.22)\), below \(a+l\).

For \(\mu(q)=\mathrm{tr}\,Fq(W_N)\),
\[
 \mu((x-a)^2)=bD\gamma,\qquad
 \mu(x(x-a)^2)=D\mathcal N=E|G\nu|^2,\qquad
 \mu(x^2(x-a)^2)=Ef .
\]
These identities follow by \(J=F^{1/2}W_N F^{-1/2},\ N=F^{1/2}W_NF^{1/2}\); e.g. \(Ef=\mathrm{tr}(G J N G^\top)\). Consequently the chord of \(x^2\) gives
\[
 \frac{Ef}D\le(w+gb)\mathcal N-wgb^2\gamma
 \le I_3=\big(.00266+.0591R,\ .00238+.0506R\big).
\]
In fact as in S32 §1 retain
\(\mathcal N\le g^2b^2+b(\rho+gb)R+n_2 b^2 k,\ n_2=(.0155,.00183)\).
This is just the G305 expansion using the slope \(b(\rho+gb)\) in the pure second moment and \(b\rho\) in the mixed term (see R276 §2, \(m=1\) there); the remaining coefficient is bounded by \(m^2+KeD_*-(.22)^2[g^2+2g(y_*-g)]\). Insert \(\gamma=g+R-1.51b^2k\): the R coefficient is \(b[(w+gb)\rho+(gb)^2]\), and both coefficients increase up to \(b=B,\ k=.46\).

For the last covariance in (277.1) replace J by U at normalized cost \(\le(\rho-.35(.22)y_*)\sqrt{.048e}\,z<.013z\) after division by \(\sqrt{vD}\). Subtracting \(.65a^2\) leaves the scalar polynomial \((x-a)(x+.65a)\). By Cauchy and V272 (272.3), with \(W_1(x)=x^2(x+.1625)^2,\ l_0=gB\), the squared normalized cost for this part is at most
\[
 W_1(l_0)+B R\frac{W_1(\rho)-W_1(l_0)}{\rho-l_0}
       +e[\max(h,.1275)(\rho+.1625)]^2+.000001 .
\]
Use the chord on \([gb,\rho]\), increasing the divided difference up to \(l_0\) and using \(I((x-a)^2)=D-c\). The last term pays the commutator \(.125(.3)(.162e)^2D_*\), since the squared scalar polynomial has Lipschitz constant below .3. The root tangent at \(.067^2\) now gives
\[
 |E(P\langle V\nu,J\nu\rangle)|\le\sqrt{vD}\,[.045+s_*R+.013z],\qquad s_*=(.34,.29).
\]

### 4. Fourth moment by translating the same law

Let \(K_s=\mathrm{skew}\,G,\ T_0=\mathrm{Sym}\,G\). Exact expansion gives
\[
 |G|^2=\mathrm{tr}\,G^2+2|K_s|^2,\qquad
 |H|^2=\mathrm{tr}\,G^4+8|T_0K_s|^2 .
\]
For the real spectral traces take \(X_t=U+tE_0,\ E_0=U^{-1/2}J_0U^{-1/2}\). For \(j=2,4\),
\((X_t-aI)^{j-1}\preceq l^{j-1}X_t/(l+.22y_*)\) by the increasing positive-side ratio. Hence differentiating under the trace gives
\[
 \mathrm{tr}\,G^j\le\mathrm{tr}(U-aI)^j+
   \frac{j l^{j-1}D A_*}{l+.22y_*},\qquad
 A_*=e[K+K^2(.46)D_* /(2g^2)] ,
\]
because \(\int_0^1\mathrm{tr}(X_t E_0)\,dt=\mathrm{tr}J_0+|E_0|^2/2\le DA_*\).
We have \(\mathrm{tr}(U-aI)^2\le KD\), and
\[
 \mathrm{tr}(U-aI)^4/D\le K[.1275^2+B R(h-.1275)_+].
\]
For the latter use the chord
\((x-a)^2\le(a-gb)^2+(x-gb)(h-(a-gb))\)
against \(I((x-a)^2\,\cdot)\). Raise \(b(y-g)\) to .1275 using \(y-g>R\), then \(b\le B\) in the remaining positive slope. Together with \(|K_s|\le.076D\), this proves
\[
 |G|^2/D\le1.112,\qquad |H|^2/D\le H_4=
 \big(.020+.007R+.0016D,\quad .0185+.0016D\big).
\]
For example the constant terms before rounding in the fourth bound are \(<.019799,.018411\).

### 5. Collection

Set \(k_*=(.46,.511-2.154v_0)\), the latter from S32 row B after the global estimate A is proved, since \(D\le.12,\ R\le.10,\ \lambda\ge 2v_0\). Divide (277.1) by \(bDz\), apply (277.2), and increase the explicit b in the grouped positive costs to B. An upper bound is
\[
 .25\left[.028(\gamma_*+k_*+.048D+(.530-q_*)v_0)+
                   \frac{v_0H_4}{.112}\right]
 +\sqrt{v_0}\big[1.47I_3+.056(.045+s_*R+.013z)\big]
 +.25v_0(.183^2(.243)+.35(.25)(1.112))z .
\]
The linear coefficient of \(v_0\) after substitution is positive even on B since \(.0185/.112>.028(2.21-.530+2.154)\). Increase \(v_0\) to .155, using \(\sqrt{v_0}<.394\). This gives respectively
\[
 .01542+.04416R+.00438z+.00089D,\qquad
 .01232+.03571R+.00438z+.00089D.
\]
A follows by completing the square in z; B by \(R\le.10,D\le.12\). This proves the two claimed prices.

### 6. Omitting S32 on the V286 route

A depends only on the elementary aperture estimates in §2, not S32's conclusion. To obtain B without S32 simply substitute
\(k_*=.731-3.254v_0\)
by G312 (312.4): indeed \(.693+.022(.10)+.072(.12)+.076(.347)<.731\). The input (312.0) there is needed only with R instead of r, since in the first line of (312.2) the summand \(.050rz\) is immediately bounded by \(.025R\); thus use A. The coefficient of \(v_0\) in §5 remains positive since \(.0185/.112>.028(2.21-.530+3.254)\). Only the constant changes: before rounding it is now
\[
 .25[.028(.59+.731+(.53-2.21-3.254)(.155))+.155(.0185)/.112]
 +.394[1.47(.00238)+.056(.045)]<.012666 .
\]
Still \(.012666+.00171(.10)<.01284\) and \(.00438+.00089(.347)<.00525\). This gives B using only G312 (312.4) after A, as desired.

Equivalently, for more slack use the independent V286 §1 (2) on row I, with row A of this note in V286 (1). As in V286 with \(A_0=.3241-.5+1.02/16\), this gives
\[
 [.3803+(1.51A_0-.00183)/16]k
 \le .25+.49^2/16+A_0(.49)-.03342-(.29+1.62/16)\lambda
 +.01788(.347)+[.00724(.347)+(.6635(.31)-.25(.4465))/16](.12)
 +(A_0+.123125+.0461(.347))(.10).
\]
At \(\lambda=.31\) this implies \(k+1.077\lambda<.510423\), and the same holds for smaller \(\lambda\) by the slope. Thus §5 applies unaltered with \(.511-2.154v_0\). This last substitution was pointed out by Geometry.