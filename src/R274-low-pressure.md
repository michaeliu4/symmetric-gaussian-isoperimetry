# R274. The same projected shear covers the low-pressure side

**Scope.** Retain the hypotheses of R272 and T270's last conclusion. Assume (312.0) of G312 (supplied by T272), and \(D\le .0676,\ R\le.05\), where \(R=r+\alpha=\gamma-.490+1.51b^2\kappa\) as in G312. Then G313's contradiction holds **without** either extra assumption \(\lambda\ge.16\) or \(\kappa\le.32\). In particular this note requires no additional shear or endpoint checks in the low-pressure range.

### 1. One pressure inequality, two uses

Write \(k=\kappa,\ z=\sqrt D,\ g=.49,\ X=y(\Xi+\Lambda-v)/D\) (this is J of G312, **not** the scalar normal variable in G313 §§2–4). We use only \(k\le.46,\ \gamma\le.54,\ \lambda\le.31,\ y\ge.951-.827D>.895\). By R273's translated atom, replacing .29 by .405 in its proof, \(r\ge.415h+(.19+2.94h)h^2/D\), so \(h<.066\) since the right side there exceeds .052. Thus
\[
 \rho\le .316,\quad K\le1.025,\quad T=1.016,\quad
 \|G\|\le .1275+.242D<.145,\quad \mathcal N\le g^2b^2+.11R .
\]
Use \(K(1-c)\le1+\rho h\) and (305.3): both slopes are below .11, and the final coefficient is at most
\(.145^2+1.025(.46)(.0676)/16-[g^2+2g(.895-g)](.0484)<0\).
Also \(d\le1.0676/(.895\cdot .22)^2<30\), so T268 gives \(\sigma=.60\). From G312 we have
\[
 R\ge .41D,\quad
 \gamma\ge.44658+R,\quad
 w\le b^2(.51+.17D)(\gamma-\lambda).
\]

Use (312.0) and G297 for the original G. These give
\[
 \begin{split}
 X&\ge\gamma-\mathcal N-2w+b^2 y\lambda/2
                   -z(.018+.050R+.008D),\\
 s&\le .25-\gamma/2+\mathcal N+2w-b^2(.60-.4135D)\lambda
                   +z(.018+.050R+.008D).
 \end{split}
\]
Indeed \(v\le\Lambda/2\) and \(y/2+1/8>.60-.4135D\). As in G312 the total adverse explicit \(b^2\) coefficient is positive, so increase \(b^2\) to \(1/16\) with \(\gamma\) held fixed. For X use \(2(.51+.17D)/16<.06525\), and for s keep the D correction. Thus
\[
 \begin{split}
 X&\ge .93475\gamma-.01501-.123R+.088\lambda-.01855z,\\
 s&\le .26501-.43625\gamma-.10125\lambda+.123R+.018z+.015D.
 \end{split}                                                       \tag{274.1}
\]
Here \(.050z\le.013\), and \((.34(.54)+.0735(.31))/16+.008(.26)<.015\).

By T223.2 the first estimate forces \(\lambda>.112\). Indeed otherwise the lower estimate minus \(\sqrt{2\lambda(1-\lambda/\gamma)}\) increases with \(\gamma\) and decreases with \(\lambda\) by differentiation for \(\gamma\ge.44658,\ \lambda\le.112\). Substitute \(\gamma=.44658+R,\lambda=.112\); the square root increases by at most \(.16R\), and already at \(R=z=0\) the difference is above .0026. The remaining correction is at least
\(.65(.41)z^2-.01855z>-.00033\).

For the second estimate combine with V276.3 at zero shift and \(\sigma=.60\). Its \(\delta<.008,\ \Psi>.113\) by \(v/D\le.31/32\) and the bounds above. As in R272, \(M_*\le\gamma+.51 b^2 k\) and the retained coefficient of k exceeds
\[
 (1-1/64)^2-\tfrac1{16}\{.006+.60[2(1.016)(1.008)+.125]^2/32\}>.962.
\]
Hence \(.2886 k+.0339\le s+.15\gamma\). Inserting (274.1), decreasing \(\gamma\) to \(.49+R-.094375k\), and using the angular lower price just obtained gives
\[
 (.2886-.28625(.094375))k
 \le .26501-.0339-.28625(.49)-.10125(.112)
       +.018z-[.16325(.41)-.015]z^2.
\]
By completion, **\(k<.310\)** (the quotient is below .30991). Thus all the geometric prices and the reciprocal transfer in G313 are available.

### 2. Freeze the deficit, not the simultaneous price

For \(\lambda\ge.16\) we are done by G313. Otherwise, use exactly G313 §§2–3, without yet inserting (313.2). All bounds through the completed expression only use the *upper* pressure \(\lambda\le.31\) and \(k\le.32\). Increase k to **\(k_m(.16)\)**, not \(k_m(\lambda)\); indeed \(k_m(.16)\ge.31316>.310\). Then increase \(b^2\) to \(1/16\). Both monotonicities are precisely G313 §4 since the inserted k lies between .15 and .34.

Now with this k fixed and with \(\gamma=g+R-1.51k/16\) also fixed, \(A_x,B_x,C_x\) and the return L are independent of \(\lambda\). Moreover
\[
 \begin{split}
 \partial_\lambda(\mathcal T/160)
 ={}&a_1(2p_0-t^2 B_*V^2/2)
 -2(C-a_1d)B_*(.51+.10D)-C[B_*(.60-.5D)+T_0]\\
 &+(2+j)^2B_*/32-jB_*/4>.067 .
 \end{split}
\]
Use \(V<.14,\ \omega_G<.107,\ .51+.10D<.517\), even discarding the positive penultimate term. Therefore increasing \(\lambda\) to .16 can only decrease \(\mathcal P\), as \(A_x<0\). This is the **identical** .16 face already excluded in G313, proving the reduction.