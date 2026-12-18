# S98zza. A Gaussian change of radius and an 81-rank bound from pressure .20 onward

**Scope.** Suppose a T133 positive maximizing paired-hazard contact has \(b\ge .20\). Its essential rank obeys
\[
                                \boxed{\ n\le81\ } .
\]
The inputs concern actual compact convex dimension-free winners, including ordinary and free-line stability, not arbitrary fixed-ambient minimizers. This bound uses neither S98zz's conclusion nor an exclusion of lower pressures. It is not a pressure exclusion.

## 1. Keeping pressure in the rank aperture

Suppose \(n=d+1\ge82\); then by R27
\[
                       .20\le b\le2/\sqrt{83}<p_0=.22 .
\]
Use S98zy–zz notation \(a=1/Eu,\ y=a/b,\ B=ab,\ Q=Es^2,\ \Lambda=1-B-Q=b^2L,\ V_A=E|A-a\Pi|^2,\ T=E\operatorname{tr}A(A-a\Pi)^2/b\), with \(\theta=\operatorname{tr}(A^3)/s^2=s\chi,\ q=s^2,\ G=|A^2-\theta A|^2,\ \kappa=EK/b^2,\ R=T-\kappa,\ j=J(\theta,\theta)/b^2,\ m=Es\). Here \(k\) always denotes the integer knot index. By R165,
\[
 0\le\kappa\le T<.451,\quad L\le l T<.557,\quad l=1.233,\qquad
 Q>.934,\quad m>.951,\quad E\theta^2<2.32b^2 .
\]
Use the S80 trace \((n+1)B\le2+b^2L\):
\[
 B<.0245,\qquad a\le(2/b+.557b)/83<.123,\qquad 1/2\le y<.61.
\]
In particular
\[
 \begin{aligned}
 V_A&=da^2-1+B-b^2 L
 \le(2y-1)(1-B)-b^2(1-y)L\\
 &\le .98\left(\frac4{83b^2}-1\right)+.557(2/83-.04\cdot.39).
 \end{aligned}
\]
The upper bound decreases even after multiplication by b, hence
\[
                         V_A<.206,\qquad b V_A<.20\cdot.206 .          \tag{A.1}
\]

Write x for the T133 reference reciprocal radius, and \(\delta=x/b-y\). As in S98zz §4, by S98s the lower bound on \(x/b\) is
\[
 \frac{\sqrt{1+b^4/4}-b^2/2}{1+.413 b^2}\ge 1-.913b^2 .
\]
Also \(x/b<1\). Thus
\[
 .353<1-.913 b^2-\frac{2/b^2+.557}{83}\le\delta<.5 ,
\]
where the expression on the left is increasing on this interval.

## 2. The paired gradient prices

Put \(z=EG/b^2,\ r=\sqrt{R/T}\) (zero if \(T=0\)), and set
\[
 \lambda=1.14,\quad H(r)=l+\lambda r,\qquad
 Z(r)=2.198(1-r^2)+p_0 H(r),\qquad \mu_+=.35 .
\]
By R162–165, with \(t=\sqrt{1-B}\),
\[
 H_*:=E(s-t)^2(s+t)/b^2\le H(r)T,\qquad
 v:=\operatorname{Var}s/b^2\le 2.281 T
\]
using \(\sqrt{l/(1-p_0^2)}<\lambda\). As in R165 §1 with the G173 pair \((3.2,2.198)\),
\[
 T\le \sqrt{V_A z}+b\sqrt{Lj}+B L,\qquad
 \sqrt{j}\le
 \sqrt{\frac{2[Z(r)T-3.2z]}{2-1.25p_0}}+
                   \mu_+ r\sqrt{T/(1-p_0^2)} .
\]
Indeed \(Eq\chi/Q\le b\sqrt{2.32/.934}<\mu_+\). For any \(\tau>0,\ \eta\ge0\) complete two squares, canceling z exactly:
\[
 \sqrt{V_A z}+\eta b\sqrt{Lj}
 \le \frac{V_A}{6.4\tau}
 +\left[\frac{\tau}2 Z(r)
       +\frac{\eta^2 p_0^2 l}{\tau(2-1.25p_0)}
       +\eta p_0\mu_+\lambda r\right]T .                            \tag{A.2}
\]
Use \(\eta=1,\tau=.418\) and rearrange the bound for T. Thus
\[
                    C(r)T\le V_A,\qquad C(r)=.992-.376r+1.228r^2.
\]
Directly, \(6.4\tau[1-.0245l-\tau Z/2-p_0^2l/(\tau(2-1.25p_0))-p_0\mu_+\lambda r]\)
has coefficients \(>.99237,-.37506,1.22893\) respectively. Consequently \(T<.22\). Also
\[
 h:=E(s-1)^2(s+1)/b^2
 =H_*+y[1-m+\Lambda/(1+t)]\le H(r)T+.024
\]
by \(1-m=(B+b^2(L+v))/(1+m)\), with \(t>.98\).

## 3. The gain from the Gaussian change of radius

Use the exterior kernel \(\mathscr G(c,\sqrt q)\) in S98zy, with
\[
 I_c(t)=\int_0^t\frac{r}{1+cr}\,dr,\quad
 A_t=\int_0^t\frac{r^2}{(1+cr)^2}\,dr,\quad
 B_t=\int_0^t\frac{r^3}{(1+cr)^3}\,dr,\quad
 D(c)=\mathscr G(c,\sqrt{1-bc}).
\]
For \(b/2\le c\le b\), set \(w=\sqrt{2I_c(t)}\). Then
\[
 \boxed{\qquad e^{-bt-t^2/2}\,dt\ \le\ e^{-.64 w^2}\,dw .\qquad}      \tag{A.3}
\]
Indeed \(dt/dw=w/t+cw\), so \(t\ge w+cw^2/3\): the putative lower function has derivative at most the same right side at that function, by \(1/(1+cw/3)\ge1-cw/3\). The right side decreases in t, proving the comparison also from zero by continuity. Hence
\[
 dt/dw\le1+2cw/3+c^2w^2/9\le e^{2cw/3}.
\]
In addition to \(w^2/2\) the exponent pays at least
\[
 (b-2c/3)w+bc w^2/3+cw^3/3
 \ge w^2(2\sqrt{(b-2c/3)c/3}+bc/3)\ge .14 w^2
\]
by concavity in c and the endpoints at \(b=.20\). As in R156, \(A_t\le w^3/3,\ B_t\le w^4/4\).

### Tangent losses

Write \(g(q)=\mathscr G(a,\sqrt q),\ F(q)=\partial_c\mathscr G(a,\sqrt q)\) (derivative in the first argument), \(f_1=F(1)\). We claim
\[
 \begin{split}
 -g'(1)&<.183,\quad
 0\le g(q)-g(1)-g'(1)(q-1)\le c_s(s-1)^2(s+1),\\
 0\le f_1[1+\nu(q-1)]-F(q)&\le.252(s-1)^2(s+1),\quad
 \nu=F'(1)/f_1\in[0,.21],
 \end{split}                                                        \tag{A.4}
\]
where \(s=\sqrt q,\ c_s=.138\) for \(s\le3\) and .069 otherwise.

For g, (A.3) bounds \(-g',g''\) by the corresponding derivatives in magnitude of \(\sqrt{\pi/2}/\sqrt{1.28+q}\). Its tangent loss at 1 divided by \((s-1)^2(s+1)\) is
\[
 \sqrt{\pi/2}\frac{1+s}{v}\frac{v+2r_0}{2r_0^3(v+r_0)^2},\qquad
 v=\sqrt{1.28+s^2},\quad r_0=\sqrt{2.28}.
\]
Use \((1+s)/v\le1.5/\sqrt{1.53}\) for \(s\le.5\), and \(\sqrt{1+1/1.28}\) otherwise. Evaluating the decreasing second factor at \(s=0,.5,3\) for the corresponding ranges gives upper bounds .132, .138, .069.

For F repeat S98zy §1: at \((a,b)=(.123,.22)\) the two upper bounds on \(E_1\gamma\) there are .419 for \(q=1\), .272 for \(q\ge2\), proving the tangent sign and slope. For its cost, differentiate \(F(q)=q\int A_t e^{-bt-t^2/2-qI_a}\,dt\) twice. Drop the positive term in \(F''\), then (A.3) gives \(-F''\le8/[3(1.28+q)^3]\). The tangent loss is therefore at most
\[
 \frac{4(q-1)^2}{3(2.28)^2(1.28+q)}
 \le .252(s-1)^2(1+s),
\]
using \((1+s)/(1.28+s^2)\le (1+\sqrt{2.28})/(2\cdot1.28)\).

### Integrated comparison

The upper bound (zy.2) now becomes
\[
 \frac{D(x)-D(a)}{b}
 \le f_1\left[\nu T+\frac{1-\nu}{1-B}
    \left(\sqrt{V_A z}+\tfrac b2\sqrt{Lj}\right)\right]
       + b(.183L+.170 h).                                         \tag{A.5}
\]
Indeed apply the same signed cancellation in S98zy §2 using (A.4). The \(\mathscr G\) tangent in the curvature variable at a costs zero for \(s\le3\) by R156, and at most \(.018(s-1)^2(s+1)\) above 3 since \(.812/3+.123\cdot2/27<.288\). This last loss is absorbed by replacing .069 by .138 on the tail. Thus \(.138+.252\cdot.123<.170\).

In the opposite direction we have
\[
 f_1>.110,\quad
 \frac{D(x)-D(a)}{b}\ge\delta[(1-b^2) f_1+b(.148-.099\delta)].        \tag{A.6}
\]
Here R157–158 §2 give, with \(p_0=.22\),
\[
 f_1\ge\frac{\exp[-1.33p_0+3.323a/(3(1+.75a\cdot6/3.323))]}
             {6(1+.75a\cdot1.33)^2}>.110 ,
\]
decreasing in a through .123. Also, for \(a\le c\le x\),
\[
 -\partial_q\mathscr G(c,\sqrt{1-bc})\ge
 \frac{\sqrt\pi}8\frac{e^{-2p_0/\sqrt\pi}}{1+4p_0/(3\sqrt\pi)}>.148 .
\]
In this display \(\partial_q\) means differentiation of \(q\mapsto\mathscr G(c,\sqrt q)\); the estimate uses \(I_c\ge t^2/[2(1+2ct/3)]\) by Jensen, then the \(t^2e^{-t^2}\) mean. Finally,
\[
 \partial_{cc}\mathscr G(c,1)\ge
 \frac{15\sqrt\pi}{144}\frac{e^{-1.806p_0}}{(1+.75\cdot1.806p_0)^4}
 -\frac{3\sqrt\pi}{16(1.14)^{5/2}}>-.198 .
\]
This is exactly the R157 lower estimate with the negative term \(2\int B_t e^{-bt-t^2/2-I_c}\) improved by (A.3). Integrating the derivative as in R157 proves (A.6). All numerical bounds here follow using \(3.14159265<\pi<3.14159266\) and the degree-five lower Taylor polynomial for \(e^{-v}\) at \(0\le v\le.4\).

## 4. One pressure interval, one quadratic

Let \(P(r)\) denote the bracket in (A.2) with \(\eta=.5,\tau=.37\). By (A.1–2),
\[
 T\le .206/C(r),\quad bT\le .20\cdot.206/C(r),\qquad
 \sqrt{V_A z}+\tfrac b2\sqrt{Lj}\le .206/(6.4\cdot.37)+P(r)\,.206/C(r).
\]
Use (A.5–6). The lower side increases in \(\delta\in[.353,.5]\); the \(f_1\) coefficient there exceeds .335, whereas that on the upper side is \(<.25\) by \(C(r)>.96,\ P(r)<.51\). Therefore substitution of .110 for \(f_1\) is safe. Multiplying the resulting lower minus upper estimate by \(C(r)\), we find the following quadratic must be nonpositive:
\[
 \begin{split}
 &\Big[.353((1-p_0^2).110+.20(.148-.099\cdot.353))
 -\frac{.110(1-\nu).206}{(1-.0245)6.4\cdot.37}-.22\cdot.170\cdot.024\Big] C(r)\\
 &\quad-.206\left[
 .110\left(\nu+\frac{1-\nu}{1-.0245}P(r)\right)
 +.20(.183l+.170 H(r))\right].
 \end{split}
\]
At \(\nu=0,.21\) respectively, the three coefficients in ascending order exceed
\[
 (.00486,-.02296,.05147),\qquad (.00449,-.02329,.05202).
\]
Both lower quadratics have negative discriminant, hence are positive. Affinity in \(\nu\) gives the contradiction. This proves the claimed rank bound.
