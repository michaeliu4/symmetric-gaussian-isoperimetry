# S-OPTION-32. The opposing parity shear translated in the moving width

**Conditional normal fit for the .22–.25 alternative; not an exclusion.** Assume S30, R272 and T270's final lower price:
\[
 0<D\le.24,\quad \gamma\le.61,\quad \lambda\le.31,\quad k=\kappa\le.46,\quad
 \max(.78,.951-.827D)\le y\le1-.575\gamma D .
\]
Use the smooth compact positive ordinary core and notation of G312, including \(g=.490,\ z=\sqrt D,\ R=r+\alpha=\gamma-g+1.51 b^2 k\); take T268 and T272. Then
\[
 \boxed{\begin{array}{rl}
 k < .565-1.319\lambda+.061z+.032D+.035R &\quad\text{always},\\
 k < .4831-1.077\lambda+.050z+.024D+.067R
  &\quad D\le.135,\ R\le.10 .
 \end{array}}
\]
In particular the second line implies \(k<.485-1.075\lambda+.05z+.07D+.055R\). The complementary slope in \(w\) is from the **same** pressure displacement; no separate scalar upper estimate on a dual energy is needed.

## 1. Two apertures

On the global and narrower rows respectively use
\[
\begin{array}{c|rrrrrrrr}
 &\sigma& K & \rho &m& \gamma_* &N_1&N_2&z_*\\ \hline
 A&.49&1.07&.403&.183&.61&.131375&.0155&.49\\
 B&.59&1.05&.370&.161&.59&.123125&.00183&.368
\end{array}
\]
where \(K\ge\|\Sigma^{-1}\|,\ \rho\ge\|U\|,\ m\ge\|G\|\), and \(b\|F^{-1}\|\le2.071,\ \|\Sigma\|\le1.016\) throughout. Indeed the first row is R272 §1 at zero pencil parameter with G312 §1 for \(\sigma\) (T268). On B we have \(y>.839\), hence \(d\le (1.135-.839(.0484))/(.839(.22))^2<33\), and \(\gamma\le g+R\). Put \(h=(\|U\|-a)_+\). Translate the top atom as in R273 §1, retaining \(y-g\ge.349\) in place of .29:
\[
 .10\ge r\ge.415h+(.15+2.94h)h^2/D .
\]
Here \(2(.49-.46/16).45>.415,\ (.349)(.8875)^2/1.07-.51(.45)^2>.15\). Thus \(h<.120\), since the right side at .120 exceeds .1034. Use \(K_{\rm actual}(1-c)\le1+(.25+h)h,\ c\le.02875D\), and \(\|G\|\le.1275+.242D\) by R273.

By (305.3) on both rows,
\[
 \mathcal N\le g^2 b^2+N_1R+N_2 b^2 k;
\]
the slopes are bounded by \(.25(\rho+.25g)\), the last coefficient by
\(m^2+K(.02875)D-[g^2+2g(y-g)](.0484)\). Furthermore
\[
 w\le b^2(.51-.125D)(\gamma-\lambda).
\]
Indeed in G308's symmetric estimate retain \(y-g\) in place of \(1-g\). The added coefficient of D from the Sylvester and anticommutator prices is at most
\((.11(.25)+2.071/8)(.46)\);
subtract \(.575\gamma\) using \(\gamma\ge.49-1.51(.02875)>.44658\).

## 2. Retain the overlap

Use V276.3 with \(\omega=.145,\ \ell=.855,\ h_\omega=1+\omega-b^2/4,\ \tau=\ell+b^2/4,\ d_*=\ell\tau+b^2/8\).
For rows A,B respectively the direct substitutions give
\[
 \delta\le(.01994,.01323),\quad
 \Psi\ge p=(.1103,.1114),\qquad
 \sigma(1+\omega)^2[2(\ell+1/64)(1+\delta)+.125]^2/(32\ell^4)
 \le H=(.1358,.1615).
\]
Use \(v/D\le.155/16\). With \(M_*\le\gamma+.51b^2 k\), the remaining positive \(b^2k\) coefficient is at least
\[
 \frac{(1+\omega-1/64)(1-2\ell(.51))}{4(\ell+1/(128\ell))}>.04178.
\]
Do not simply estimate the \(\gamma\) term at zero pressure. We have
\[
 \frac{h_\omega\ell\tau}{2d_*}
 =\frac{1+\omega}2-b^2\left(\frac18+\frac{h_\omega}{16d_*}\right)
 \le\frac{1+\omega}2-.218b^2.
\]
Consequently with \(h_0=1+\omega-1/64\),
\[
 \frac{\sigma}2\{[h_0^2+(.04178-H)/16]k+p\}\le
 s+[\omega+\omega^2/2+\sigma((1+\omega)/4-.109b^2)]\gamma-2\omega\lambda.
\]

By G297 on the original G and T272, with \(v\le\Lambda/2\),
\[
 s\le .25-\gamma/2+\mathcal N+2w-b^2(.60-.4135D)\lambda
       +z(.01788+.0461R+.00724D).
\]
In the combined upper bound increase the explicit \(b^2\) to \(1/16\) at fixed \(\gamma\). This increases the bound since
\(g^2-.60\lambda>0,\ (1.02-.25D)(\gamma-\lambda)>.109\sigma\gamma\).
Now put
\[
 A=-.5+\omega+\omega^2/2+\sigma(1+\omega)/4+(1.02-.109\sigma)/16<0,\qquad
 U_*=\sigma[h_0^2+(.04178-H)/16]/2+(1.51 A-N_2)/16 .
\]
In \(A\gamma\) decrease \(\gamma\) to \(g+R-1.51k/16\); use the original \(\gamma>.44658\) in the favorable \(D\gamma\) term. This gives
\[
 U_* k\le .25+g^2/16+Ag-\sigma p/2-(2\omega+1.62/16)\lambda+.01788z
 +[.00724z_*+(.4135(.31)-.25(.44658-.31))/16]D
 +(N_1+A+.0461z_*)R .
\]
Here \(U_*=(.29651373828125,.36301204296875)\). The five coefficients after division in each row are bounded above by
\[
\begin{array}{rrrrr}
.564947 &-1.31950&.060301&.031787&.034235\\
.483090 &-1.07778&.049255&.023531&.066721 .
\end{array}
\]
This proves both lines. No dependence on G313 or any terminal exclusion.
