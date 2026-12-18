# R142. The mixed knot test scales to the uppermost prescribed knot

Let \(k\ge10,\ \ell=1/\sqrt k,\ N=k+1,\ d=N-1=k,\ m=\tau_{k,k+1},\ v=1-m\). Let \(P=I_N(v)\le J=j_{k+1}(m)\). Use the same geometry and regularity as R141 and suppose
\[
 \begin{split}
 &0<\theta_0\le b,\quad .86\ell\le b\le1.1\ell,\quad b-\theta_0\le.175\ell^3,\\
 &I_N(v+PT)\ge P(1+\theta_0 T-cT^2)\quad(0\le T\le.324\ell),\qquad
 c=1-.43\ell^2 .
 \end{split}                                                          \tag{142.1}
\]
Here \(H-u=b\) on the boundary of the smaller-side chamber. Take \(P<.58,\ .40<v<.5\). Then **\(U=Eu>0\) is impossible.** The S98-series knot estimates of Stability are separate inputs to verify (142.1) at a positive maximizing B058 deficit, or at equality on a sharp profile. In particular this is not an assertion for \(N>k+1\); the available mass interval for the \(j_{k+1}\) lower support then need not extend through the stipulated T range.

## Scalar constants for R141

We give the modifications in full to avoid an asymptotic stability claim. Set \(0\le r\le .55\ell^2,\ h=2r+r^2\le1.131\ell^2\). Use R141's dilation variables with 9 replaced by d. For all such r,
\[
 .970<M<1.031,\quad M'\le1.135,\quad E_r t\le1.12d,\quad
 E_r t^2\le1.6d^2,\quad (1+r)^2\operatorname{Var}_r t\le3d.            \tag{142.2}
\]
For the upper perimeter bound use T32 at \(h\le1.5/d\). To be explicit about the changed pressure size: its only use of the small pressure restriction in the ascent estimate is through a radial variance bound. Here Jensen gives \(M\ge e^{-dr^2}>.970\), and the moment proof of (141.2) works independently of M: with \(X=E_r t,\ Y=E_r t^2\), one has \(X\le d+b\sqrt X,\ Y\le(d+2)X+b\sqrt{XY}\), giving the stated X,Y bounds. For \(y=(1+r)\sqrt{\operatorname{Var}_r t}\), the corrected square gives
\[
 y^2\le 2d+(b^2/8)(y+2)^2+h\sqrt{Y}\,y .
\]
At \(y=\sqrt{3d}\) the right side divided by d is at most \(2+1.21(.1)(\sqrt3+2/\sqrt{10})^2/8+1.131\sqrt{4.8/10}<3\). Therefore \((1+h)\operatorname{Var}_r t\le3d\). In T32's integrated identity up to \(h\) the variance correction in units of \(b^2/4\) is at most \(3d h^2/96\) using \(K(z)\le bz(1-z/h)\), whereas the leading square term is at most \(1-h/[3(1+h)]\). This proves \(M\le e^{b^2/4}<1.031\). Finally \(M'\le b\sqrt d M\) since \(U_r\ge0\) implies \(X\le d\).

For (141.3) write \(\mathcal M(h)=M(\sqrt{1+h}-1)\). Completing the square in \((\log\mathcal M)'\) gives \(\mathcal M(2h)/\mathcal M(h)\le \exp(b^2\log 2/8)\). Hence the second moment of the normalized tilt is at most
\[
 e^{d h^2/2+b^2\log 2/8+dr^2}\le e^{1.05\ell^2}\le1+1.11\ell^2.
\]
Using S7 gives
\[
 U_r\ge U-\sqrt{.555\ell^2 U(U+b)}\ge-\tfrac b2(1-\sqrt{1-.555\ell^2})\ge-.16\ell^3.
\]
In particular \(S(r)>-.10\ell^5\).

Stop at \(S=.324\ell\) or \(R=.55\ell^2\), whichever comes first. In the former case \(R\ge.313\ell^2\) because \(S'\le1.031/\ell\). Now
\[
 .989R\le L\le1.031R,\quad A\ge(1-.752R)L^2,\quad .45R\le B/L\le R.
\]
Indeed \(M\ge1-dr^2,\ L^2-A\le2.135(1.031)R^3/3\), and \(B\ge .970(R^2/2-R^3/3)\).

In (141.5) use \(c,2c,-.08\) in place of \(.95,1.9,-.1\) throughout the definition of \(D_\sigma\) and its main terms (do not change \(a(r)\)). Replace the error bounds by
\[
 \mathcal E_0\le .010 d R^4(b+4|w|)^2,\qquad
 \mathcal E_\sigma\le .020 d R^4(b+4|w|)^2+1.9d R^2\sigma^2.
\]
These follow exactly as in R141 with \(M(p)M(q)/L\le1.076/R,\ |k-k_0|\le2.16\sigma r\) and \(a(r)\ge1.94r\).

## Closure

If \(S\ge.30\ell^3\), use zero shift. Write \(R=t_0\ell^2,\ S=s_0\ell,\ z=\ell^2\le.1\). The bound on \(D_0/(S\ell^3)\) is
\[
 .175-.86(.45)t_0+(-.43+.752t_0)s_0
  +.010t_0^2 (1.1 z t_0+4s_0/.989)^2/s_0 .
\]
For \(s_0=.324\) this is bounded above by setting \(z=.1\) and maximizing the convex function of \(t_0\in[.313,.55]\), giving endpoint bounds \(<-.0037,-.0256\). For \(t_0=.55\) it is convex in \(s_0\in[.30z,.324]\). At \(s_0=.30z\) drop the negative term in \(s_0\); the final term is linear in z so use \(z=.1\), giving total \(<-.034\). Thus \(D_0<0\), a contradiction.

Otherwise \(R=.55\ell^2,\ -.10\ell^5<S<.30\ell^3\). Take \(\sigma=.15\ell^3\). The first two main terms total at most \(bR(.10\ell^5)\le .00605\ell^6\), since \(.86(.45)(.55)>.175\). The shift term is at most
\[
 .15(.970)\left[.175-.86(.55)/1.055+.14(.30)+.951(.15)\right]\ell^6
 <-.0129\ell^6
\]
using \(|2c-a(R)/L|<.14\). The error is at most
\[
 [.020(.55)^4(1.1+4(.30)/(.989(.55)))^2+1.9(.55)^2(.15)^2]\ell^8
 <.0033\ell^6 .
\]
Hence \(D_\sigma<0\).

For the final normal-leg comparison note
\[
 |\lambda|\le1.10\ell(1+\ell\sqrt t),\qquad
 \sigma|\lambda|\le.2475\ell^4+.0825\ell^6 t .
\]
The additional tilt from h to \(h'=h-.165\ell^6>0\) costs at most
\(\exp((.2475+.0825)\ell^4)\,1.031/.970<1.08\).
As a result \(E_R(|\lambda|+\sigma)\le 2.28\ell,\ E_R[(|\lambda|+\sigma)^2e^{\sigma|\lambda|}]\le 1.08(2.28)^2\ell^2\).
The true mass change T satisfies \(0<T<.48\ell^3<.324\ell\) by coarea as in R141: the lower ordinary Gaussian perimeter bound .3 applies throughout. With \(\theta=\theta_0-2cT\in(0,1.10\ell]\), the same positive-part bound as there applies (\(\sigma\theta<.003\)); the resulting second-order coefficient is at most
\[
 -.5+(.5\cdot1.08+.003)(2.28)^2(.1)+1.1(2.28)(.1)/2<-.08.
\]
Thus \(D_\sigma\ge c(T-S-\sigma M_R)^2\ge0\), the final contradiction.

**Review.** Stability independently cold-passed the scaled moment bounds, the endpoint constants and the normal-leg transfer; for the last .003 term also use the unweighted square moment (E_R(|\lambda|+\sigma)^2\le (2.28)^2\ell^2). The coordinator checked the transfer to the exact S98s hypothesis in B064.
