# T136. Explicit angular costs for the moving-reference normal dual

Use R158's scalar conjugacy and corrected tangent, with \(0<b\le.38,\ C\ge\gamma/2\ge0\). Let \(\kappa_i\ge0,\ q=\sum_i\kappa_i^2>0,\ \lambda=\sum_i\kappa_i^3/q,\ G_i=\kappa_i^2(\kappa_i-\lambda)^2,\ G=\sum G_i\). Define, on the positive density domain with value \(+\infty\) otherwise,
\[
 \phi(v)=v-\log(1+v),\qquad V_A(t)=t^2/2+\sum_i\phi(t\kappa_i),\qquad
 V_0(t)=t^2/2+\frac q{\lambda^2}\phi(t\lambda),\qquad L_i=V_i^* .
\]
The chosen reference matches both second and third moments; its multiplicity is allowed to be real. The two inequalities below give a gain in \(L_0-L_A\) at the *reference* optimizer, including inward past the actual focal cutoff. They need no geometric regularity. They do not yet bound the integrated support price of a minimizing chamber.

## 1. Inward: an explicit dual allocation

For all \(p,u\ge0\),
\[
 L_A(-p)\le \tfrac12(p-qu)^2+q\int_0^u\frac{t}{1+\lambda t}\,dt
 -\sum_i G_i\int_0^u
 \frac{t^3(A_t+2y_i)}{A_t^3(A_t+y_i+y_i^2)}\,dt ,
 \qquad A_t=1+\lambda t,\quad y_i=\kappa_i t.                      \tag{136.1}
\]
Indeed \(\phi^*(\beta)=-\beta-\log(1-\beta)\) for \(\beta<1\). Put
\(f_i(t)=t(1+\kappa_i t)/(1+\lambda t)\).
The dual trial \(\beta_i=-\kappa_i f_i(u)\) has \(\sum\kappa_i\beta_i=-qu\), so Fenchel gives the upper bound
\[
                L_A(-p)\le\tfrac12(p-qu)^2+\sum_i\phi(\kappa_i f_i(u)).
\]
In the last sum the ith derivative in t of \(\phi(\kappa_i f_i(t))\) is
\[
     \frac{\kappa_i^2 t}{A_t^2}
       \frac{(1+y_i)(1+(1+A_t)y_i)}{A_t+y_i+y_i^2}.
\]
For \(A=A_t,\ y=y_i,\ v=A-1\) the fraction on the right is exactly
\[
     A+\frac2A(y-v)
      -(y-v)^2\frac{A+2y}{A(A+y+y^2)} .
\]
Sum with weights \(\kappa_i^2\), use cancellation of the linear term, and integrate. There is no assumption that \(u\) lies below \(1/\max_i\kappa_i\).

For \(0\le z<1/\lambda\), take \(u=z/(1-\lambda z),\ p=z+qu=-V_0'(-z)\). The first two terms of (136.1) are exactly \(L_0(-p)\). Changing integration variable to \(r=t/(1+\lambda t)\) thus gives
\[
 L_0(-p)-L_A(-p)\ge D_-(z):=\sum_i G_i\int_0^z
 \frac{r^3(1+2\kappa_i r)\,dr}
 {(1-\lambda r)[(1-\lambda r)(1+\kappa_i r)+\kappa_i^2 r^2]} .          \tag{136.2}
\]
The coordinate \(-z\) need not belong to the positive domain of the actual chamber. If a bound in \(\kappa_{\max}\) suffices, the minimum of the integrand over \(0\le\kappa\le\kappa_{\max}\) occurs at one of the two endpoints: the numerator is affine and the denominator convex in \(\kappa\).

## 2. Outward: retain the curvature of the conjugate

For \(z>0,\ p=V_0'(z)\), write
\[
 D(z)=\sum_i G_i\int_0^z\frac{r^3}{(1+\lambda r)^2(1+\kappa_i r)}\,dr,
 \qquad c_z=1+\frac q{(1+\lambda z)^2}.
\]
Then
\[
 L_0(p)-L_A(p)\ge D_+(z):=\frac{D(z)}{1+8D(z)/(c_z z^2)} .             \tag{136.3}
\]
To see this, the exact Taylor remainder for the reciprocal under weights \(\kappa_i^2/q\) gives \(V_A(z)-V_0(z)=D(z)\), including first derivatives. In particular \(0\le t=L_A'(p)\le z\). Then
\[
 L_0(p)-L_A(p)\ge D(t)+c_z(z-t)^2/2
 \ge D(z)(t/z)^4+c_z z^2[1-(t/z)^2]^2/8 .
\]
Here \(V_0''\ge c_z\) on the interval and \(D(t)/t^4\) is nonincreasing. Minimize the quadratic in \((t/z)^2\). For a simpler bound without integration use
\[
 D(z)\ge\frac{z^4}{4}\sum_i
 \frac{G_i}{(1+4\lambda z/5)^2(1+4\kappa_i z/5)}
\]
by Jensen with weight \(r^3\).

## 3. Moving reference and the normalization correction

Put \(Y_i=\int W(t)e^{-bt-V_i(t)}dt\), \(W(t)=C+\gamma\,\operatorname{sgn}(t)/2\).
If \(G=0\), all positive curvatures coincide and \(Y_A=Y_0\). Otherwise the multiplicity \(q/\lambda^2>1\), so the tangent formula of R158 is valid. Let
\[
 \epsilon=L_0(-b)-L_A(-b),\qquad
 \mathcal D=\int_{\mathbb R} W(t)e^{-bt-V_0(t)}D_{\operatorname{sgn}(t)}(|t|)\,dt ,
\]
where the integrand is zero outside the reference domain. Then
\[
 \boxed{\quad
 Y_0-Y_A\ge e^{-\epsilon}\mathcal D+
            [1-(1+\epsilon)e^{-\epsilon}](Y_0-\gamma/b),\qquad
 0\le\epsilon\le \frac{G b^4}{4(1+q)^4(1-b/2)^3}<.000092 .
 \quad}                                                               \tag{136.4}
\]
Indeed substitute (136.2)–(136.3) into R158's exact tangent at \(L_0\), retaining the constant offset. For \(-b=V_0'(-z)\) one has \(z\le b/(1+q)\), hence \(\kappa_i z\le b/2\) for every i. Test \(L_A(-b)\) at \(-z\) and use the reciprocal Taylor remainder on the common interval:
\[
 \epsilon\le V_A(-z)-V_0(-z)=\sum_i G_i\int_0^z\frac{r^3}{(1-\lambda r)^2(1-\kappa_i r)}\,dr .
\]
Finally \(G/q^2\le 4/27\) since \(\sum(\kappa_i/\sqrt q)^4\le(\lambda/\sqrt q)^{4/3}\), and \(q^2/(1+q)^4\le1/16\). The possible negative contribution of the normalization term is at most \(\epsilon^2\gamma/(2b)\); it may not be dropped for arbitrary \(\gamma\). As \(q\to1\), \(\max_i\kappa_i\to0\), \(C\to1/\sqrt\pi,\ b,\gamma\to0\), Fatou on fixed t intervals gives the correct leading angular saving \(\liminf 4(Y_0-Y_A)/G\ge3/4\) where \(G>0\).

In this note the two-node interpolation to be compared with \(Y_0\), the radial drift, and the centered support price are deliberately separate. The estimate is a scalar angular rebate, not a uniform integrated sign for those terms.
**Status.** Preserved as the Transport lane's explicit conjugate angular price. Unlike the cold-passed T137 chord, this full quantitative error packet has not been independently replayed by the coordinator.
