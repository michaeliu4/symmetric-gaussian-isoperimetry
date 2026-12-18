# T147. The coupled derivative sign through pressure .10

**Scope.** Work under V109–110's T133 hypotheses, \(.065\le b\le.10\), \(a=1/U\in[b/2,b],\ \ell^2=d a^2\le1.32,\ d\le4/b^2\). The last two bounds use V108 and R27. Use **the updated blend**
\[
  \beta=\min(1,(z-.10)_+/.83),\quad r=\beta^2,\quad z=aH/s,\quad R=-2.4s(.93-z)_+ . 
\]
Thus both the .065 and .865 in the original V109 blending weight are changed; nothing else in its derivative sign changes. This is important because \(z\) can approach \(a>.065\) when a principal ratio tends to one. We prove the first sign of (109.1) a.e. without any principal-angle cutoff. This does **not** assert its scalar sign or a complete comparison.

Use T144 notation, especially \(p=\max_j\alpha_j,\ \alpha=A/s,\ s=|A|,\ x=\operatorname{tr}\alpha^3\) (here p is **not** the normalized support). Write \(\nu=\min(s,1),\ K=|\nabla A|^2-|\nabla s|^2\). Specifically,
\[
 {\cal H}+[P/s+2.4z(.93-z)_+-.024]K+P_s|\nabla s|^2
   +P_z\nabla z\cdot\nabla s+P_x\nabla x\cdot\nabla s
   +2.4{\bf1}_{z<.93}s^2|\nabla z|^2
 \ \ge\ |\nabla f|^2+\left(1+\frac{bsp}{1-b\min(4,sp)}\right)|\nabla h|^2.          \tag{147.1}
\]
Here \(h=r h_L+(1-r)h_H\), and similarly \(f,P\), with L the low trial of V100–101/T144 including .0065 and H given by
\[
 h_H=1.28-.25\min(s,2),\quad f_H=.27+.67s,\quad P_H=.67^2s+.08\min(s,2).
\]
The angular hinge \({\cal H}\) is exactly V102/T144. The only scalar input from V110 we need is
\[
 -.013\le D(x)\le.004,\quad -.136\le D'(x)\le0\quad(0<x\le.10),\qquad D(.10)\le-.005 .
\]
These follow from (110.1), using \(b^2/2\le ba\le b^2\) and monotonicity; the argument of D is frozen at .10 above .10.

## 1. Codazzi and the support correction

Use the singleton blocks of T144 §§1–2: normalize by \(\partial_i s=1\), write
\[
 t=\alpha_i,\quad v_j=\nabla_i A_{jj},\quad \sum\alpha_jv_j=1,\quad
 K_i=3\sum v_j^2-2v_i^2-1,\qquad l=s\partial_i z=a\sum v_j-z .
\]
With \(g=F'\) the T144 power hinge, \(Q=\sum_j\alpha_jg(\alpha_j)\), (144.2) gives \({\cal H}_i\ge\nu Q(J-K_i)\). As there, distinct triples have no scalar derivatives and contribute at least \(-\nu Q K_{\rm triples}\); no zero singleton gradient is omitted by the normalization (equivalently use homogeneity and continuity). A.e. derivatives on ties and threshold levels are as in T144 §1.

For \(z\le.10\), the H trial works immediately: \(Q\le.226,\ P_H/s\ge.4489\), and \(.08>.25^2/.8\) on \(s\le2\); for \(s>2,\ h_H'=0,\ P_H'=f_H'^2\). For \(.10<z<.93\) let
\[
 \omega=2.4z(.93-z),\quad\theta=P/s-.024+\omega-\nu Q,\quad
 d_j=\alpha_j(\alpha_j-x),\quad e=3D'(x)\min(1,s^{-2}){\bf1}_{x\le.10}.
\]
The index d on \(d_j\) is unrelated to the dimension. Use the following blocks; the first c,k choice in a row is for \(s<1.0015^{10}\), the second for larger s.
\[
\begin{array}{c|c|c|c|c|cc|cc}
 &r&p\le p_0&Q&J&c&k&c&k\\\hline
 A &[0,.70]&1&[0,.226]&0&.72&.90&.72&.90\\
 B &[.70,.90]&.780&[0,.113]&.435&1.32&1.085&.86&1.005\\
 C &[.90,.958]&.701&[0,.057]&1.50&1.55&1.105&.90&1.04\\
 D &[.958,1]&.675&[0,.021]&1.50&1.8&1.10&.90&1.04\\
 E &[.958,1]&.675&[.021,.034]&1.50&1.8&1.135&.90&1.04\\
 F &[.958,1]&.675&[.021,.034]&2&1.8&1.10&.90&1.04\\
 G &[0,.70]&.425&0&0&1.2&1.50&.8&1.37\\
 H &[.70,1]&.425&0&0&1.65&1.315&.8&1.37
\end{array}
\]
Use G,H exactly for \(x\le.10\); take E if \(t\le.60\), F if \(t>.60\) where both otherwise apply.

Here are the guards. In A–F use
\[
 z\le at+\sqrt{(\ell^2-a^2)(1-t^2)},\qquad
 x\le p-(pz-a)^2/(\ell^2p-az)
\]
as in T144; the latter follows from Cauchy weighted by \(p-\alpha_j\), with zero denominator read by continuity or the trivial \(x\le p\). For each ratio the t upper bounds T in A,B,C,D–F are, respectively,
\[
 1-.26 r,\quad .780-.36(r-.70),\quad
 .701-.41(r-.90),\quad .675-.44(r-.958).
\]
Indeed \(zT>.10\) away from the trivial A endpoint, and \((z-.10T)^2-1.31(1-T^2)>0\) by polynomial expansion as specified below. On B and D–F the second inequality gives \(x\le.50,.343\) respectively by substituting \(p=p_0,\ a=.10,\ \ell^2=1.32,\ z=.794,.912\) as in T144 (when \(pz<a\) replace a first by \(pz\)). Use \(Q\le.226x\) since \(g(y)/y^2\) is nondecreasing. For C, D–F and the pure case \(z\ge.93\) the second inequality above gives \(x\le.38,.343,.32\) by the indicated substitution with \(p_0=.701,.675,.656\) and \(z=.887,.912,.93\) respectively. For each of these (and also \(p_0=.65\) when \(p\le.65\) in D–F), \(x\le p_0^3+.47^3\). This gives \(Q\le p_0g(p_0)\) as follows: \(H(v)=v^{1/3}g(v^{1/3})\) is convex on \([0,p_0^3]\), since at \(v=t^3\) its derivative \(28(t-.47)_+^3(5t-.47)/(3t^2)\) is nondecreasing. Thus the sum is maximized by concentrating cubic weights up to the bound \(p_0^3\), with the remaining part at most \(.47^3\), where the hinge vanishes. In B, the T144 hinge gain above .725 is at least \(\min(.4375,2(1-.78^2)^2/.78^2)>.435\). In C–F the gain through .725 is at least 1.50. In F, \(Q\ge.021\) forces \(p>.65\) via this argument with \(p_0=.65\); \(x\le.343\) then forces the singleton \(t>.60\) to equal p, with all other entries \(<.47\). Only its own hinge is active, and its gain is at least 2 by T144 §1 with \(t\le.675,\ tg'/g\ge4\cdot.675/.205\).

On G,H, indeed anywhere \(x\le.10\), Cauchy on the other entries gives
\[
 t^3+(b/2)(1-t^2)^{3/2}\le x
\]
using \(d\le4/b^2\). This forces \(p<.425\) (use \(b=.065\) and monotonicity above .425) and \(x\ge t^3+.024\) for every t. In particular there is no hinge. The second, **support-sensitive** Cauchy bound
\[
 t^3+\frac{a(1-t^2)^2}{z-at}\le x
 \quad\Longleftrightarrow\quad
 a\le z\frac{x-t^3}{1-2t^2+tx}                                      \tag{147.2}
\]
will repay the linear derivative of D.

Exactly as in T144, completing squares gives for \(\eta=\beta c\)
\[
 \theta K_i+r e\,d\cdot v\ \ge\ \theta(kr+2\eta l)+re C_e
        -\frac{r^2 e^2}{12\theta}D_e,                                \tag{147.3}
\]
provided
\[
 3(1-\eta(z+2at)/3)^2+(1+2t^2)(2\eta z-1-\eta^2(\ell^2+2a^2)/3-kr)\ge0 .
\]
For the last guard, divide first by \(1+2t^2\) to see monotone lower substitutions in the positive squared term: replace t by T, using .60 on E and .425 in G,H; replace \(2at\) by \(.20T\), except on H where \(2at\le.052\) by (147.2); replace \(\ell^2+2a^2\) by 1.34. In both polynomial guards take ordinary Bernstein coefficients in \(\beta\) on the intervals
\[
 [0,.837],\quad [.8366,.9487],\quad [.94868,.97878],\quad [.97877,1]
\]
for A,B,C,D–F and the first and \([.8366,1]\) for G,H. Remove a factor \(\beta^2\) in A. The first guard's remaining coefficients exceed .00027, the second's .00555. The strict \(\theta\) bound used here is checked independently in §2.

To evaluate the last two terms of (147.3) write \(M=1+2t^2\):
\[
 C_e=\frac{2d_i}{M}\left[t(1-\eta z/3)+\eta a/3\right]
                +\frac{\eta(a-xz)}3,\qquad D_e=|d|^2+2d_i^2/M.
\]
Only G,H need these. Since \(a\le xz,\ |d|^2\le x(p-x)\le.0325\), \(D_e\le.061\) and \(C_e\le.087\). In detail for \(d_i<0\), use \(d_i\ge-.0025\); otherwise \(d_i\le T_0=t[t(1-t^2)-.024]\). Check \(.087M-2tT_0,\ .0285M-2T_0^2,\ .052(1-2t^2+.10t)-1.86t(.10-t^3)\) on \([0,.425]\) with cuts .25,.35: the minima of ordinary Bernstein coefficients exceed .00129,.00081,.00225 respectively; the last proves the guard \(2at\le.052\) on H.

For H with \(c=1.65\) improve to \(C_e\le .087-.070r\). For \(v=t-x\ge0\), inserting (147.2) and simplifying exactly gives
\[
 C_e\le\frac{t}{M}\left(2tv-\frac{\eta z v^2}{1-t^2-tv}\right).
\]
Use \(\eta z\ge1.5345 r\) and interpolate in r between the bound .087 at 0 and .017 at 1. The latter follows because
\[
 Av^2+Bv+C=(.017M-2t^2 v)(1-t^2-tv)+1.5345t v^2\ \ge0 .
\]
On \([0,.30]\), \((4AC-B^2)/t\) has Bernstein coefficients \(>.029\). On \([.30,.425]\) the derivative in v at \(v=t-.10\) has coefficients \(>.035\), and the value there has coefficients \(>.00141\) with cuts .36,.40. Thus (147.3) has total error at worst
\[
 -r\left[e_0 J_e+\frac{.061e_0^2}{12\theta}\right],\qquad
 e_0=.408\min(1,s^{-2}),\quad J_e=.087-.070r\,{\bf1}_{c=1.65}
\]
on G,H, zero elsewhere. This uses \(e\le0\), not an absolute value estimate for \(C_e\).

## 2. Radial square with the support coordinate

Repeat the expansion of T144 §3, defining \(Y_L=P_L/s,\ Y_H=P_H/s,\ h_s=r h_L'+(1-r)h_H'\), similarly for \(f_s\), and \(h_\Delta=(h_L-h_H)/s,\ f_\Delta=(f_L-f_H)/s\). Use \(d_0=1-.10p_0s\) up to 4, and \(1/d_0=1+.10s/.60\) above 4, so \(1/d_0\) dominates the h price in (147.1). Drop the nonnegative \((1-r)(P_H'-f_H'^2-h_H'^2/d_0)\), and lower \(\nu Q J\) to \(r\nu QJ\). This leaves \(r[A+B l/\beta+C(l/\beta)^2]\) with
\[
\begin{split}
 A={}&P_L'-f_L'^2-h_L'^2/d_0+(1-r)[(f_L'-f_H')^2+(h_L'-h_H')^2/d_0]
           +k\theta+\nu QJ-e_0 J_e,\\
 B={}&(2/.83)[Y_L-Y_H-2 f_s f_\Delta-2 h_s h_\Delta/d_0]+2c\theta,\\
 C={}&2.4-r(2/.83)^2[f_\Delta^2+h_\Delta^2/d_0],
\end{split}
\]
minus the charge \(r\cdot.061 e_0^2/(12\theta)\); take \(e_0=0\) off G,H. Thus it suffices to check
\[
 \theta>0,\ C>0,\qquad 4AC-B^2>0\ \text{on A--F},\quad
 \theta(4AC-B^2)-.061e_0^2 C/3>0\ \text{on G,H}.
\]
These are positive definiteness tests; the last is the determinant with a third diagonal \(\theta\) and a corner entry \(e_0\sqrt{.061/12}\) coupling only to A. The matrices are affine in \(Q,D\) separately, then jointly in \(r,\omega\). Use each endpoint of Q,D (the D interval is \([-.013,-.005]\) off G,H, \([-.013,.004]\) otherwise). On each r row check the two endpoints with \(\omega=.927(1-r)\) or \(\omega=\omega_{\rm low}\) where
\[
 \begin{array}{c|ccccc}
  r&0&.70&.90&.958&1\\
  \omega_{\rm low}&.1992&.258&.090&.038&0 .
 \end{array}
\]
Indeed \(\omega=1.992(.10+.83\sqrt r)(1-\sqrt r)\) is concave between its lower chord and the given affine upper bound.

For the exact one-variable checks throughout this section and the next, use s up to 1, then \(w=s^{-1/20}\) on the same four enclosing intervals and with the same L formulas as T144 §3. Split the s interval at .6 in this section. Clear one positive factor d in each of A,B,C (not \(\theta\)): \(d=1-.10p_0s\), \(w^{20}-.10p_0\), or .60 in the first, middle three, and final intervals respectively. In the last \(d/d_0=.60+.10w^{-20}\); the negative exponent cancels, as in T144. The bounds \(\theta\ge.046,\ d C>.324\) hold on all vertex checks. For the determinant signs just displayed after clearing \(d^2\) the ordinary Bernstein coefficient lower bounds are
\[
 \begin{array}{c|ccccc}
 A&1.06&1.03&.115&.0206&.331\\
 B&.46&.43&.095&.0193&.232\\
 C&.41&.38&.091&.0208&.228\\
 D&.054&.0091&.029&.00779&.080\\
 E&.060&.011&.047&.0107&.111\\
 F&.091&.050&.062&.0136&.143\\
 G&1.57&1.69&.457&.100&.834\\
 H&.000431&.019&.019&.0056&.041
 \end{array}
\]
The largest degrees are \(8,250,250,250,210\). All checks here and throughout this note mean the minimum, at collected ordinary degree n on \([u,v]\), of
\([y^j](1+y)^n P((u+vy)/(1+y))/\binom nj\) for \(0\le j\le n\). A companion rational replay is supplied.

## 3. The pure low trial

For \(z\ge.93\) use \(r=1\) and **no** l gradient or l compensation. The ratio guard gives \(p<.656\); set \(\theta_0=P_L/s-.024\). The radial sign left to prove per normalized block is
\[
 B_0+\mathcal H_i+\theta_0 K_i+ e\,d\cdot v\ge0,\qquad
 B_0=P_L'-f_L'^2-h_L'^2/d_0.
\]
First suppose \(x\le.10\). Use \(p_0=.425,\ \mathcal H_i=0\). Completing as in (147.3) with \(\eta=0\) gives at least
\[
 B_0+1.20\theta_0-.087e_0-.061e_0^2/(12\theta_0),
\]
by \(3/(1+2\cdot.425^2)-1>1.20\) and the global bounds on \(C_e,D_e\) at zero slope. Here \(\theta_0\ge.046\); multiplying the last expression by \(d\theta_0\), the coefficient lower bounds in the five intervals are .000152, .00183, .00213, .00211, .00493 at both endpoints of the D interval. Positivity between them follows by concavity before clearing \(\theta_0\).

For \(x>.10\) take \(p_0=.656,\ e=0\). The normalized hinge scale \(h=\theta_0/\nu\) (not a trial function) satisfies \(h\ge.14\) and also \(h\le.26\) for \(s\ge.5\), by the same radial polynomial checks on \(s\ge.5\) (\(\theta_0-.14\nu>.00073,\ .26\nu-\theta_0>.036\)); below .5 use \(.046+.043s+.054975s^2>.14s\). We claim the stronger G141 estimate
\[
 {\cal H}_i+\theta_0 K_i\ \ge\ 
 \begin{cases}
 .60\theta_0,&s\le.5,\\
 .804\theta_0+.0209\nu,&s\ge.5 .
 \end{cases}                                                       \tag{147.4}
\]
Divide by \(\nu\), and by affinity first take \(h=.14,.26\). Write \(Q_o=Q-tg(t)\) for all terms except the singleton. By the **sum** divided difference inequality in T144 each non-singleton hinge contributes at least \(1.50 Q_o\) in aggregate after reserving the full singleton term with \(g(t)/t\). Thus the lower estimate is
\[
 (h-tg(t)-Q_o)K_i+g'(t)D_i^2+\rho g(t)D_i
       +2[g(t)/t]\sum_{j\ne i}v_j^2 +1.50 Q_o ,
 \quad D_i=v_i-t,\quad0\le\rho\le1.
\]
Since \(Q\le p_0g(p_0)<.023\), by affinity in \(Q_o\) one may test 0 and \(h-tg(t)\). At the latter the singleton lower bound in T144 gives \(1.50h\); at zero and \(t\le.47\) use \(K_i>1\). At zero and \(.47<t\le.656\) use G141's Cauchy square without any other-eigenvalue error, setting
\[
 D_1=h-tg(t)+(1-t^2)g'(t),\quad B_1=h-tg(t)+g(t)/t .
\]
This gives \(2D_1 B_1(1-t^2)/(D_1+2t^2 B_1)\); clearing \(t(D_1+2t^2B_1)\) in its comparison with \(.804h+.0209\) gives coefficient minima \(>.0000155\) at both h endpoints over cuts \(.47,.54,.55,.60,.656\). This proves the second line for \(.14\le h\le.26\). For \(h>.26\) add the ordinary Codazzi lower bound \(K_i\ge 3/(1+2\cdot.656^2)-1>.60\), giving the needed first line as well.

Finally \(d\) times \(B_0\) plus the corresponding bound in (147.4) (also multiplied by d) has coefficients \(>.00888,.01023\) on \([0,.5],[.5,1]\) and \(>.00444,.00243,.00145,.00407\) on the four subsequent intervals, for both endpoints of \([-.013,-.005]\). All distinct triple terms retain nonnegative sign since \(\theta_0\ge .14\nu>\nu Q\). This proves (147.1).
