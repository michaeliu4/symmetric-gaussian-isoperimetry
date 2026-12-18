# R193–194. Discrete angular transfer through .152 at pressure .15

Use a T133 paired hazard knot with \(0<b\le.15\), R179 and T140 notation. In fact only \(c=\pi^{-1/2}\le C\le.567,\ |\gamma/b-1|\le.00192\) and the positive normalized curvature spectrum \(\alpha_i\) (zero slots permitted) are used for the angular comparisons. Put \(x=\sum\alpha_i^3,\ V=\sum\alpha_i^4-x^2,\ G=s^4V,\ s>0\). Take
\[
 Y_\alpha=\int(C+\tfrac12\gamma\operatorname{sgn}t)e^{-bt-t^2/2}
         \prod_i\psi(s\alpha_i t)\,dt,\quad
 \psi(y)=(1+y)_+e^{-y}.
\]
Write \(Y_a\) for the same functional with the product replaced by \(\psi(sat)^{1/a^2}\) at a real angle a, and \({\cal B}_\theta(s)=(2/(1+s^2))^{5/2}\) below one and \(s^{-5}\exp[\theta(1-s^{-2})]\) above.

## R193. Paying both discrete junction errors, not only the real angle

For \(x\le.152\) write overlines for linear interpolation at x between \(\ell=1/\sqrt{j+1},\,a=1/\sqrt j,\ j=\lfloor x^{-2}\rfloor\), so \(a<.153\). Suppose at these two nodes
\[
 4(1-Y_z(s))\ge4(1-Z_z)+\delta_z H_z,\qquad \delta_z=s^2+bzs-1,
\quad \frac{H_a-H_\ell}{a-\ell}\ge
 \begin{cases}-2b&s\le.75,\\-2/(1+s^2)&s\ge.75.\end{cases}
\]
These are separate radial inputs. Set \(\widetilde H=\overline H+.005b^2 s\theta_0(s)\) where \(\theta_0\) is one through .50, zero from .75, affine in between. Then
\[
 \boxed{4(1-Y_\alpha)\ge4\overline{(1-Z)}+\delta_x\widetilde H+
                   .700\,{\cal B}_{1}(s)G.}                            \tag{193.1}
\]
The result is a scalar gain, not an integrated exclusion. The same calculation below proves \(4(\overline Y-Y_\alpha)\ge.700\,{\cal B}_1(s)G\) before paying any radial error; (193.1) leaves enough specifically to pay the stated error.

### 1. Two entropy slopes

Write \(u=1/s,\tau=2/(1+u^2), v=1-u^2\). Let \(d\mu=2z^4e^{-z^2}dz/\Gamma(5/2)\) on \(z>0\). The first inequality of T140 §1 gives
\[
 4(Y_x-Y_\alpha)/G\ge C\Gamma(5/2)s^{-5}
       \int_0^{2.95} e^{v z^2/2}{\cal H}(z)\,d\mu.
\]
If \(V=0\) the spectrum is an integer node and no chord estimate is needed. Otherwise r is the \(\alpha_i^2(\alpha_i-x)^2/V\)-weighted mean angle; \(r<.534\), \(V\le xr\), \(V\le x(.534-x)\le.059\). Use
\[
 {\cal H}=\tfrac12\sum_\pm
 \frac{e^{-D-\xi\pm T}}{(1\pm.8xz)^2(1\pm.8rz)_++\omega V z^4/4},
\qquad
 \omega=1-.385\,{\bf1}_{z\le1.75}.
\]
Here \(h=\gamma/(2C),\ \xi=-\log(1-h^2)/2\le.405b^2\le.0092,\ 0<\eta=\operatorname{atanh}(h)/b\le.91\),
\(D=(-\log(1-x^2z^2)-x^2z^2)/(2x^2)\),
\(T=(\operatorname{atanh}(xz)-xz)/x^2+b(\eta-uz)\).
Indeed the real-angle log comparison gives loss at least \(1-e^{-w}\) where \(w=Vz^4/[4(1\pm.8xz)^2(1\pm.8rz)_+]\), infinite w allowed. Through 1.75 one has \(w<.90\), so \(w/(1-e^{-w})\le1+w/2+w^2/12\le1+.615w\); elsewhere \(1+w\) suffices.

On \(0\le z\le2.95,\ xz<.449\). Apply the same R162 §2 entropy inequality with \(l=kxz,\ A=.15xz^3\); the two slopes k below have \(l<.81,A<.586\). Explicitly T140's result becomes
\[
 {\cal H}(z)\ge 1-\xi+xb L_1+x^2L_2+x^4L_4+xr Q
\]
where \(h_0=.15,\ X=.152\) and
\[
\begin{split}
 L_1&=(h_0 z^3-kz)(\eta-uz),\\
 L_2&=(3.2k-.64-k^2)z^2-(.25+k/3)z^4+(h_0/3-h_0^2)z^6,\\
 L_4&=-.64k^2z^4-(.20+.237k)z^6+(h_0/5+kh_0/4)z^8-kh_0^3z^{10}/2-h_0^4z^{12}/4,\\
 Q&=(1.6k-1.28)z^2+(1.024k-1.28k^2)X^2 z^4
          -\omega(1+k^2X^2z^2)z^4/4-C_k(z-2.34)_+,\\
 C_k&=.4(.534)^{-3}\left(1+(k-.8)^2/(3.2k)\right)^2.
\end{split}
\]
The two remainder constants use \(1/6+.449^2/[8(1-.449^2)]<.20,\ 1/5+.449^2/[7(1-.449^2)]<.237\). The clipping price \(C_k\) follows because \((.8rz-1)_+/r^4\) increases through .534, \(1/(.8\cdot.534)>2.34,\ x\ge r^3\), and \((1+l)(1-.8xz)\le1+(k-.8)^2/(3.2k)\).

Denote the integral against \(z^i d\mu\) through 2.95 by brackets. The following are lower bounds on the six terms, the linear term separated into its two parts, with \(x=X,\ b=.15,\eta=.91\) for the table only:
\[
\begin{array}{c|c|rrrrrr}
 i&k&.9908[1]&.15X[\eta(h_0z^3-kz)]&.15X[kz^2-h_0z^4]&X^2[L_2]&X^4[L_4]&.534X[Q]\\\hline
 0&1.46&.98704&-.03154&.05332&-.01184&-.01017&.00439\\
 2&1.79&2.43993&-.11076&.22016&-.21874&-.05898&-.03392
\end{array}
\]
As in T140, each \(z^j\) moment up to y is
\(2\sum_{m\ge0}(-1)^m y^{5+j+2m}/[m!(5+j+2m)]/\Gamma(5/2)\);
truncations 64,65 with \(1.77245385090<\sqrt\pi<1.77245385091\) suffice. In both rows the coefficient of \(\eta\) is negative. Thus for \(u\le1\),
\[
 m=\int{\cal H}\,d\mu\ge.933,\quad
 c_1=\tfrac12\int z^2{\cal H}\,d\mu\ge1.008;
 \qquad u\ge.60\implies m\ge.965,\quad c_1\ge1.06 ,
\]
with integrals still through 2.95. No dependence on xb was lost except discarding a positive contribution or using \(xb\le.15X\). Jensen gives \(m e^{v c_1/m}\), which after division by \(e^v\) is at least \((1-v)m+v c_1\). Consequently the real-angle price in units of \({\cal B}_1G\) is at least
\[
 .75\begin{cases}.965+.095v&u\ge.60,\\ .933+.075v&u\le.60.\end{cases} \tag{193.2}
\]

For \(u\ge1\) substitute \(z\mapsto\sqrt\tau z\), retaining only the range through \(2.95\sqrt\tau\) in the original variable. This takes out \({\cal B}_1\). The row \(i=0\) then gives
\[
 [L_1(\sqrt\tau z)]\ge.955\sqrt\tau,\quad
 [L_2(\sqrt\tau z)]\ge-.01184/X^2,\quad
 [L_4(\sqrt\tau z)]\ge-.01017/X^4,\quad[Q(\sqrt\tau z)]\ge0 .
\]
For \(L_1\) use \(u\sqrt\tau\ge1\), leaving an affine bound after division by \(\sqrt\tau\), with endpoints \(>1.61,.955\). The \(L_2\) cubic has coefficients \(4.6799,-6.1703,.9784\) to .0001 and is concave. The \(L_4\) polynomial decreases: its coefficients on powers 2–4 are \(-11.4268,-19.4258,15.0235\) to .0001, and the others negative. For Q bound the scaled hinge by \(\tau(z-2.34)_+\) and use unscaled \(\omega\), then concavity. In particular at \(\tau\le.4\) the \(L_2\) term is nonnegative. For \(\tau\ge.4\) the total lower bound
\[
 [1](1-.405b^2)+.955xb\sqrt\tau
               -.01184(x/X)^2-.01017(x/X)^4
\]
is separately concave in x and b, with all four corners above .974. For \(\tau<.4\), \(.98704-.01017>.974\) suffices. So the real-angle price is at least \(.75\cdot.974\) throughout \(u\ge1\).

### 2. Chord and radial prices

For each angle \(0<a\le.153\), hold s fixed. In R163's notation the second derivative of \(\psi(ast)^{1/a^2}\) in a is the same factor times \(z^4(z^2J_2^2-2J_3)\), where \(z=s|t|,\ y=ast,\ J_m=\int_0^1 (r/(1+yr))^m dr\) in the positive domain. Differentiation through the cutoff is harmless (power \(>42\)). From R163 the derivative is nonnegative at \(z\ge3\) inward and \(z\ge3.2\) outward, since \(4.5(1+.153 z)^2\le z^2\) there. On the remaining range
\[
 [2J_3-z^2J_2^2]_+\le K(1+y)^{-2}(.5-c_\pm z^2)_+,
\quad (K,c_\pm)=
 \begin{cases}
 (1-.4y+.2y^2,.082)&y\ge0,\\
 (1-.4y+.5y^2,.11)&y\le0 .
 \end{cases}
\]
Indeed \(4J_3(1+y)^2\le K\) by the R163 substitution, bounding
\((1+h)^{-2}\le1-2h+\Lambda h^2,\ h=y(1-w)\) by \(\Lambda=3\) or \(7.5\) respectively. Jensen gives \(J_2\ge1/[3(1+.75y)^2]\); \((1+y)^2/[9K(1+.75y)^4]\) decreases on each range \([-.459,0],[0,.49]\) by differentiation and stays above the indicated constants.

After taking out \(C e^{-z^2/\tau}\), the remaining product multiplier including \(K/(1+y)^2\) is at most 1.19 outward: use \(z^2\le.5/.082,\ y\le.378,\ \log\psi(y)/a^2\le-z^2/2+yz^2/3\), giving
\[
 (1+h)\exp\{y(z^2/3-2.4+1.2y)\}<1.19
\]
with \(h=\gamma/(2C)\le.134\). Inward use \(z\le2.14,\ |y|\le.328\); the exponent excluding the pressure weights is at most
\[
 |y|(2.4-z^2/3)+2 y^2
 \le .153z(2.4-z^2/3)+2(.153)^2z^2 <.520
\]
by differentiation. In \(w=z/\sqrt\tau\), \(1-h\le e^{-.88 b}\) and
\(buz-.88b\le.05w^2+10b^2-.88b\le.05w^2+.093\).
The multiplier is thus at most \(1.849 e^{.05w^2}\).

Consequently \(\partial_a^2Y_a\ge-C_2\tau^{5/2}/s\), with the following bounds:
\[
\begin{array}{c|rrrr}
 \tau\ge t&0&.40&.72&1\\\hline
 C_2&.625&.5&.395&.32
\end{array}
\]
Indeed with \(I(c,d,t)=\int_0^\infty w^4 e^{-dw^2}(.5-ct w^2)_+dw\), the coefficient
\(.567[1.19 I(.082,1,t)+1.849 I(.11,.95,t)]\)
is below \(.621,.492,.393,.316\), respectively. For \(t>0\) use the upper bound
\(L^{5/2}\sum_{i=0}^{60}(-dL)^i/[i!(5+2i)(7+2i)]\) with \(L=.5/(ct)\); use the complete gamma moment at zero.

The precise chord inequality R155 gives \((a-x)(x-\ell)\le x^2V\) since \(j\ge43\). Thus before radial correction the cost of the chord in units of \({\cal B}_1 G\) is at most
\(2 C_2 X^2\max(1,\tau^{5/2} e^{-v})\), where the maximum is read as 1 for \(u\ge1\). The second cost is from the exact identity
\[
 \overline{\delta_z H_z}=\delta_x\overline H+
 bs(a-x)(x-\ell)(H_a-H_\ell)/(a-\ell).
\]
Through \(s=.5\), the .005 adjustment pays it since \(-\delta_x\ge.738\) and \(2X^2 V\le.00273\). The adjustment remains favorable up to .75. From .5 to .75 the cost is at most
\(2(.15)^2 X^2 (1+s^2)^{5/2}/(2^{5/2}s^3)<.0026\);
from .75 to 1 it is at most
\(.30 X^2 (1+s^2)^{3/2}/(2^{5/2}s^3)<.00568\).
Thus on the entire left side, the combined loss in the three ranges is at most
\(.02888,.02571,.02394\), all below \(.75\cdot.974-.700\).
For \(s\ge1\), the radial correction costs at most \(.30X^2 e^{-v}/(2-v)\le.00347\).
The factor \(\tau^{5/2}e^{-v}\) increases from 1 to \(2^{5/2}/e<2.082\), and stays below 1.39 while \(v\le.64\). Thus the entire loss there is at most \(.0241\) (and below .0207 while \(v\le.36\)); for \(v\ge.64\) the loss is below .0343. Subtract from (193.2): for \(v\le.36\) use \(.75\cdot.965\), for \(.36\le v\le.64\) use \(.75(.965+.095\cdot.36)\), then \(.75(.933+.075\cdot.64)\). This proves (193.1).

## R194. Real prices to angle .30

Under the same parameter conditions
\[
 4(Y_x-Y_\alpha)\ \ge\ w\,{\cal B}_\theta(s)G,
\quad
\begin{array}{c|rr}
 x\le &w&\theta\\\hline
 .152&.723&1\\
 .20&.630&.70\\
 .25&.550&.92\\
 .30&.505&.90
\end{array}
\]
The first is already in R193. At \(x\le.20\), use T140's original row retaining \(\xi\le.0092\) and \(xb\le.030\). Its moment bounds at \(u\le1\) give
\[
 m\ge.9935\cdot.9908-1.712\cdot.03-.938\cdot.04-25.12\cdot.0016-.061\cdot.117>.848,
\]
\[
 2c_1\ge2.44\cdot.9908-4.465\cdot.03-7\cdot.04-106.6\cdot.0016-4.11\cdot.117>1.35.
\]
For \(u\ge1\) the same first row applies after scaling, as in T140. Jensen as above suffices since \(.75m>.63,\ .75c_1>.63\cdot.7\).

For \(.2\le x\le X\) with \(X=.25,.30\), use T145a with the following two changes. First \(B_+ B_-\le (1-(.8xz)^2)^2\le1-.045 z^2\) for \(z\le3\), since \(x\ge.20\). Second \(\omega=.66\) is valid through \(z=1.5\) using \(V\le.111,\ r\le.67\), since \(.111(1.5)^4/[4(.64)^2(1-.804)]<1.76\). In detail put \(Y=.63,.67\) respectively, \(L=(XY-X^2)/4,\ J=.66 L\) through 1.5 and L thereafter. AM–GM gives
\[
 {\cal H}\ \ge\ .9908\,e^{-D_X(z)}/\sqrt{R(z)},\qquad
 R=1-.045(z^2-.64)_+
 +Jz^4[2+.64(2X^2+4XY)z^2+(.8Yz-1)_+]+J^2 z^8
\]
where \(D_X=(-\log(1-X^2z^2)-X^2z^2)/(2X^2)\) and the original T140 kernel uses this new \(\omega\). R increases, since \(8Jz^2>.09\) for \(z>.8\), so the same lower estimate works after scaling on the left. T145a's moment Jensen computation with the extra breakpoint 1.50 gives lower bounds on \(.75m,.75c_1\) of \((.5518,.5467),(.5062,.4713)\), respectively. Use that computation unchanged on each interval, with the displayed J in place of L and subtract \(.045(M_2-.64)_+\) from the R denominator **before** taking the square root; \(M_j\) is the weighted conditional moment. Indeed \(\langle(z^2-.64)_+\rangle\ge(M_2-.64)_+\). The endpoint, series and Taylor rules of T145a all suffice. This proves the desired prices for \(.2<x\le.30\). To pass to smaller angles on these last two rows one needs the .20 row with exponent .80 or the strengthened argument immediately below; it is not a consequence of merely comparing .70 with .92.

For \(x\le.20\), in the range \(u\le1\), Jensen with \(.75m\ge.75\cdot.848,\ c_1\ge.675\) gives
\[
 .75m e^{v(c_1/m-.92)}\ge .75\cdot.848\,e^{.675/.848-.92}>.561 ,
\]
by monotonicity in m after substituting the lower bound for \(c_1\); here \(0\le v\le1\). This also covers .90. No discrete interpolation or radial cost is asserted on the extended rows.