<!-- Includes corrected trace term in (z.10). Independently cold-read by the Rank lane in its structural hypotheses; separate from the prescribed-value theorem. -->

# S98z. A traceless resonance identity at the double root

**Claim.** In the structural setting (x.1) of S98x there is no sequence of nonround smooth compact centrally symmetric ordinarily even-stable convex stationary cores with \(b\to0\) and \(bR\to2\), \(R-d/R=b\). Unlike the late-knot theorem R147, we need no competing profile, supergradient, prescribed mass, spare coordinate or exterior volume estimate. This is a qualitative rigidity result at the upper stability edge under (x.1), not an explicit threshold, and there is no assertion that arbitrary stable cores satisfy (x.1).

The two roots \(a=1/R\) and \(b/2\) of the pressure equation meet in this limit, so the isolated-band square used in R147 is not by itself conclusive. We derive the **traceless** normal form with a relative remainder. Its negative root is incompatible with ordinary stability on centered quadratic functions, even as the bifurcation amplitude tends arbitrarily rapidly to zero.

All estimates concern a hypothetical sequence as above, \(d\to\infty\), with Gaussian area expectation E, \(u=x\cdot\nu,\ A=d\nu,\ H=u-b,\ \Pi=I-\nu\nu^\top,\ X=x-u\nu\). Ordinary matrix norms are Frobenius; probability \(L^p\) norms are denoted by subscripts. Intrinsic scalar Gaussian drift is \(\mathscr D\). Put
\[
 a=1/R,\quad \rho=a-b/2,\quad h=u-R,\quad
 B=A-a\Pi,\quad D=EB,\quad F=|B|^2,\quad
 \delta^2=EF,\quad \sigma=|D^2|,
\]
\[
 Y=\nu-ax,\quad \epsilon=Y-Dx,\quad e=B-D .
\]
Here \(\rho\ge0\) by R27 and \(\rho=o(a)\). We assume \(\delta>0\), as the zero case is round. We keep the S98x symbols \(s=|A|,\ q=s^2,\ Q=Eq,\ U=Eu,\ m=Es,\ K\) (Codazzi defect), \(\Delta=b(E\operatorname{tr}A^3-m^2/U)\), and use \(A_*=A+\theta\nu\nu^\top,\ C=EA_*\) as in S98y; thus **D is not C**.

## 1. Relative estimates, including the spilled energy

Throughout, \(W=E|x-R\nu|^2,\ \Lambda=1-Q-b/U\). Recall
\[
 a^2 W-\delta^2=\Lambda+b(1-aU)^2/U,\qquad W=(2R-b)(R-U).
\]
By S98y, \(W=O(1),\ \delta=O(a)\). Since \(|\theta-a|\le |B|\) (the q-weighted mean of \(\kappa_i-a\)), we have \(|C-aI|\le2\delta,\ \|C\|_{\rm op}=O(a)\). Writing \(H_C=\operatorname{tr} C,\ \mu=|C|^2/H_C\),
\[
 D_C=\operatorname{tr} C(C-\mu I)^2\le
       \operatorname{tr} C(C-aI)^2=O(a\delta^2),\qquad
 \Delta\le1.001 bD_C=O(a^2\delta^2).
\]
Thus \(\Lambda\le61\Delta,\ a^2 W=(1+O(a^2))\delta^2\), and (x.3) gives
\[
 EH=d a+Eh,\quad Eh=O(\delta^2/a),\quad \|h\|_2=O(\delta),\qquad
 EK=O(a^2\delta^2),\quad \operatorname{sd}(s)=O(a\delta).
\]
For the second estimate on W one absorbs \(b(1-aU)^2/U=O(a^4)a^2 W\).

In R147 notation \(v=E\theta,\ \Theta=\operatorname{tr} C^3/|C|^2\), one has
\[
 \|e\|_2=O(a\delta),\qquad
 |D|=(1+o(1))\delta,\qquad
 \|D\|_{\rm op}=o(a),\qquad
 \sigma\ge(1-o(1))a\delta^2 .                                    \tag{z.1}
\]
Indeed R147 §§2–3 and S98y §2 give \(\operatorname{Var}_F A_*+\operatorname{Var}\theta=O(a^2\delta^2)\), \(|v-\Theta|=O(a\delta)\), \(\Theta-\mu=D_C/|C|^2\). Also
\[
 |C|^2-aH_C= a Eh+\delta^2+E\theta(\theta-a)-\operatorname{Var}_F A_*
           =O(a\delta)
\]
by \(E\theta^2=O(a^2)\). Thus \(\|\theta-a\|_2=O(a\delta)\), proving the first two assertions and \(D=C-aI+O(a\delta)\). For eigenvalues \(c_i\) of C use the lower floor \(c_i\ge(.5-10b^2)b\) and subtract its contribution in (147.4):
\[
 \sum_i (c_i-(.5-10b^2)b)c_i(c_i-\Theta)^2
 \le O(b^2)D_C=O(a^3\delta^2)=O(a^5).
\]
As \(\Theta/a\to1,\ b/a\to2\), this precludes any \(c_i\ge(1+c)a\) for fixed \(c>0\). This gives the operator assertion; the last bound follows by Cauchy in dimension \(d+1\sim a^{-2}\).

We need a relative strengthening of the leftover term \(\mathcal R=\Delta-EK\) in S98y. It follows by replacing the absolute radial tail there by a fourth-moment estimate centered at the actual mean. For \(t=|x|^2,\ l=t-Et\), one has
\[
 E l^2=2E|X|^2+bE lh=O(W),\qquad
 E(1+q)l^4=O(W/a^2)=O(\delta^2/a^4).
\]
Indeed \(E|X|^2\le W\); use the drift of t for the first, then even stability on \(l^2-E l^2\), whose gradient cost is
\(16E l^2 |X|^2\le16(Et)E l^2+16E|l|^3\). Absorb the cubic by a small multiple of \(E l^4\) plus a constant times \(E l^2\). In particular
\[
 E[(1+q)|x|;\ |x|\ge1.5 R]=O(a^3\delta^2),                         \tag{z.2}
\]
since \(|x|\le O(a^7) l^4\) there. In (y.4) the discarded terms were \(|s-mu/U|(q+m^2)+s^3\), bounded on the omitted tail by \(O((1+q)|x|)\). Thus replace \(b^{10}\) by \(O(a^3\delta^2)\) there and in (y.5), and \(4b^{11}\) by \(O(a^4\delta^2)\) in (y.6). Since \(\eta=O(a),\sqrt\Delta=O(a^2)\), (y.3) and this version of (y.6) give
\[
 (.5-10b^2)bD_C+.5\mathcal R+.01J_0
 \le .5 bD_C+.0075(\mathcal R+J_0)+O(a^4\delta^2).
\]
Consequently
\[
         E(s-mu/U)^2\le \mathcal R/2=O(a^4\delta^2).                \tag{z.3}
\]
This step is uniform with no lower bound on \(\delta\).

## 2. Regressions and tail conventions

We have
\[
 \|\epsilon\|_2+\|\nabla\epsilon\|_2=O(a\delta),
 \qquad |E\epsilon x^\top|=O(a^2\delta).                          \tag{z.4}
\]
Indeed \(\nabla\epsilon=e\Pi\). For \(N=E\nu\nu^\top,\ T=Ex\nu^\top,\ S=Exx^\top=I-N+bT\) we have \(\|N\|_{\rm op}=O(a^2)\), for example by \(\nu=ax+Y,\ E|Y|^2=a^2W,\ \|S\|_{\rm op}=O(1)\) (directional drift). Also \(T=EA+bN\) has smallest eigenvalue \(\ge(.5-10b^2)b\) and largest \(O(a)\), so \(\|S-I\|_{\rm op}=O(a^2)\), \(|S-I|=O(a)\). The odd regression (144.1), componentwise, implies
\[
 E|\epsilon|^2\le E|\nabla\epsilon|^2+b\|T^{-1}\|_{\rm op}\|N\|_{\rm op}E|\epsilon|^2 .
\]
Finally, integrating \(\nabla Y=B\) against constant columns gives \(D=E Y(x-b\nu)^\top\), and \(|E Y\nu^\top|\le\sqrt{\|N\|_{\rm op}}\|Y\|_2\). These prove (z.4).

Let \(L\) be any constant matrix with \(|L|\le1\), and write
\[
 f_L=x^\top Lx,\qquad T_L=x^\top L\nu,\quad g_L=x^\top LY,\quad
 N_L=\nu^\top L\nu,\quad j_L=Y^\top L Y .
\]
A superscript c means subtraction of expectation. In scalar polynomial tests replace L by its symmetric part when appropriate. The following estimates are uniform in L:
\[
 \begin{gathered}
 \||Lx|\|_p+\|f_L^c\|_p=O_p(1)\quad(p\text{ fixed}),\quad
 \||Lx|\,|\epsilon|\|_2=O(a\delta),\quad\|g_L\|_2=O(\delta),\\
 \||Y|^2\|_2=O(a\delta),\quad \|T_L^c\|_2=O(a),\quad
 \|N_L^c\|_2=O(a^2),\quad |E f_L-\operatorname{tr}L|=O(a).
                                                                    \tag{z.5}
 \end{gathered}
\]
Here \(\|g_L\|_2\) uses \(Y=Dx+\epsilon\); \(\||Y|^2\|_2\) follows from \(\||Dx|\|_4=O(\delta)\) and \(|\epsilon|\le1+|(aI+D)x|\), using the preceding product bound. Expand \(\nu=ax+Y\) to bound \(N_L^c\); \(|E N_L|=O(a)\) in general and \(O(a^2)\) for traceless L. Products with \(|Lx|\) use the directional integration by parts of S98v §3 and (z.4). The fixed moments of \(f_L^c\) follow from even Poincaré on successive powers, using bounded moments of \(|\nabla f_L|\le2|Lx|\) for symmetric L. Moreover
\[
 E(1+q)(1+|Lx|+|f_L^c|)^p=O_p(1).
\]
For this apply stability to centered powers of the individual absolute values using the same gradient bounds and \(|\nabla|Lx||\le1\).

Here is the leakage estimate that will be used with signed test functions:
\[
 E\big[(|e|^2+|\epsilon|^2)(a|f_L^c|+|T_L^c|+|g_L|)\big]
                         =o(a^2\delta^2),\qquad
                    E|e|^2 |Y|^2=o(a^2\delta^2).                 \tag{z.6}
\]
To prove it, first note that \(a|f_L^c|,|T_L^c|,|g_L|,|Y|^2\) tend to zero in probability and have bounded exponential moments of every **fixed** order along the sequence. For the quadratic use \(a|x||Lx|\), the fixed small exponential moment of \(|Lx|^2\) from the directional moment bounds, and the exponential moments of every fixed order of \(a^2t\) for all sufficiently large d. The last fact follows directly from
\((1-b^2/d)Et^j\le(5d/4+2j)Et^{j-1}\)
by binomial series. For the others use \(|T_L|\le|L^\top x|,\ |Y|\le1+a|x|\). All convergence is uniform in the sequential sense for arbitrary choices \(L=L_d\).

For any scalar or tensor \(Z\) of even or odd parity with \(E(|Z|^2+|\nabla Z|^2)=O(a^2\delta^2)\), the densities \(r=|Z|^2/(a^2\delta^2)\) have \(E r\log r=O(1)\) by the Brendle inequality in S98v §3 applied to \(|Z|\) (Cor. 2, arXiv:1908.10360 in that normalization). The needed upper bound on P follows from \(PU=\int_\Omega(d+1-|x|^2)d\gamma\le\sqrt{2(d+1)}\). Hence \(E r\phi=o(1)\) for any of the four nonnegative factors above, by \(M E r\phi\le E r\log r-E r+E e^{M\phi}\), first passing to upper limits at fixed M, then sending M to infinity. This applies to \(\epsilon\).

For e, restrict first to \(s\le2,\ H\ge\sqrt d/4\), multiplying e by a smooth cutoff equal to one here, supported where \(s\le3,\ H\ge\sqrt d/8\) and with gradient bounded by \(C|\nabla A|\) (intrinsic curvature derivative). On its support \(|\nabla A|^2\le C K\) as in S98x §2. Ambient differentiation of B costs in addition \(2|AB|^2\). Its integral here is \(O(a^2\delta^2)\) since \(|AB|\le a|B|+|B|^2\), \(|B|^4\le8(|D|^4+|e|^4)\), \(|e|=O(1)\) on the support, and (z.1). Thus the entropy argument applies. Where \(s\le2,\ H<\sqrt d/4\), \( |e|^2\le C(z-Ez)^2\) with \(z=(H-s)/\sqrt d\), since \(Ez\to1\). This uses the same entropy bound since \(E|\nabla z|^2\le5 EK\) by S98x §1. Where \(s>2,\ |x|\le1.5R\) use \(s\le C|s-mu/U|\), (z.3) and the pointwise bounds \(O(1/a)\) for the four factors. On the remaining radial tail use \(|e|^2\le C(1+q)\) and the factors are \(O(a|x|^2)\); as in (z.2), \(a|x|^2\le Ca^7 l^4\) there. This proves (z.6).

One useful consequence is
\[
 \big\|h^c+\tfrac12 f_D^c\big\|_2=o(\delta).
                                                                    \tag{z.7}
\]
Indeed \(\nabla h=AX=-AY/a=-\Pi Y-BY/a\). Since \(\|DY\|_2=o(a\delta)\) by (z.1) and \(\|eY\|_2=o(a\delta)\) by (z.6), the gradient of the left side has norm \(o(\delta)\). Apply even Poincaré.

## 3. Cubic polarization

Let \(|L|,|M|\le1\), L symmetric, and **assume \(\operatorname{tr}M=O(1)\)**. Then
\[
 E[\epsilon^\top M x f_L^c]=o(a\delta),\qquad
 E[(B:M) f_L^c]=o(a\delta)\quad\text{if }\operatorname{tr}L=0.          \tag{z.8}
\]
The first requires no trace constraint on L. The bounded-trace condition on M holds in particular for \(D/\delta\), since \(\operatorname{tr}D=Eh=O(\delta^2/a)\).

Set \(W_L=x f_L^c-2Lx\). Direct differentiation gives
\[
 \begin{split}
 (\mathscr D+3) W_L &=
 b\nu f_L^c+2x(bT_L^c-N_L^c)-4\nu T_L-2bL\nu ,\\
 (\mathscr D+1)Y&=-(q-1+ab)\nu=-(2a h+F)\nu .
 \end{split}
\]
For \(Z=\epsilon\) with general L, or \(Z=Y\) with traceless L, pairing gives
\[
 2E Z^\top M W_L =
 E(2a h+F)\nu^\top M W_L+
 {\bf1}_{Z=\epsilon}b E(D\nu)^\top M W_L+E Z^\top M(\mathscr D+3)W_L .
\]
The first term is \(o(a\delta)\). Indeed \(\|\nu^\top M W_L\|_2=o(1)\): \(\nu^\top Mx\) and \(\nu^\top MLx\) have \(L^2\) norms \(O(a)\) by (z.5) and the bounded traces, and fixed higher moment bounds by the directional estimates. Write \(F\le2\delta^2+2|e|^2\); the latter piece costs \(o(a\delta)\) by \(\|e\|_2=O(a\delta)\) and \(E|e|^2 |MW_L|^2=o(1)\). This follows by Cauchy from \(|e|^2\le C'(1+q)\) and the weighted moments after (z.5). The added term costs \(O(a^2\delta)\) since \(\|D\nu\|_2=O(a\delta)\).
For the last term, \(E Z^\top Mx(bT_L^c-N_L^c)=O(a^2\delta)\) by (z.4)–(z.5). For \(Z=\epsilon\), use \(\|\epsilon\|_2=O(a\delta)\) for both b terms, and split \(T_L=T_L^c+E T_L\), using \(|E\epsilon^\top M\nu|=O(a^2\delta)\) on the mean. For \(Z=Y\) use \(\|Y^\top M\nu\|_2=O(a\delta)\) by expanding \(\nu=ax+Y\); here \(\|T_L\|_2=O(a)\) since L is traceless. Thus \(E Z^\top MW_L=o(a\delta)\) in both cases. For \(\epsilon\), restore \(2Lx\) using (z.4); for Y, integrate \(\nabla Y=B\) by parts to get
\[
 E f_L^c B:M=E Y^\top M[W_L-b\nu f_L^c+2\nu T_L]=o(a\delta).
\]
This proves (z.8).

For traceless symmetric L we also have
\[
 \tfrac12 E[|Y|^2(f_L+N_L-bT_L-\operatorname{tr}L)]
           = D^2:L + o(\sigma).                                     \tag{z.9}
\]
The bracket is centered by the \(f_L\) drift. The \(N_L^c-bT_L^c\) part costs \(O(a^2\delta^2)\), by \(\|N_L^c-bT_L^c\|_2=O(a^2)\) against \(|Dx|^2\), and its weighted absolute cost against \(|\epsilon|^2\) by \(|N_L|\le1,\ |T_L|\le|Lx|\), (z.4)–(z.5). Against \(f_L^c\) replace Y by Dx at cost \(o(a\delta^2)\) by (z.6),(z.8) with \(M=D/\delta\). For any symmetric \(|M|\le1\),
\[
 E f_M^c f_L^c
 =2E\langle\Pi Mx,\Pi Lx\rangle+E f_M^c(bT_L^c-N_L^c)
 =2 M:L-2E T_M T_L+O(a^2).
\]
Here \(\|S-I\|_{\rm op}=O(a^2)\); when \(M=D^2/\sigma\), \(|E T_M|\le O(a)+a\delta^2/\sigma\). Thus the \(T_M T_L\) contribution after multiplication by \(\sigma\) is \(O(a\sigma)\) if L is traceless (use \(\|T_M\|_2=O(1),\ \|T_L\|_2=O(a)\)), and at most \(O(\sigma)\) in general. For arbitrary L the asserted bound (z.9) is replaced by \(O(\sigma)\), which is all we will need in that case.


## 4. Exact cancellation and relative normal form

For symmetric L one has the exact identities
\[
 \begin{split}
 E g_L &= D:L+bE[Y^\top L\nu],\\
 E x^\top L B Y&=\tfrac12 E |Y|^2(f_L+N_L-bT_L-\operatorname{tr}L),\\
 L_* E h f_L&=(\operatorname{tr}L) E h-E g_L-a^{-1}E x^\top L B Y
                  +(b-3a) E h g_L-E h j_L,\qquad L_*=1-a(b-2a).
 \end{split}                                                        \tag{z.10}
\]
The first is integration by parts on \(\nabla Y=B\); the second uses \(\nabla |Y|^2/2=B Y\). For the last, integrate the drift of \(f_L/2\) against h, using
\(\nabla h=-Y-ah\nu-BY/a,\ \nu\cdot Y=-ah\).
Since \(|Eh|\le O(\delta^2/a)\), \(|\operatorname{tr}L-L_*E f_L|\le O(a)\), and \(E g_L=D:L+O(a^2\delta)\), (z.9)–(z.10) imply for arbitrary symmetric L of norm at most one
\[
 \operatorname{Cov}(h,f_L)=-D:L+O(\sigma/a+a^2\delta).
\]
In particular, when L is traceless,
\[
 \begin{split}
 E h g_L &= Eh\, E g_L-D^2:L+o(\sigma),\\
 E j_L &=D^2:L+O(a^2\delta^2),\qquad
 E F T_L =\delta^2 E T_L+o(a^2\delta^2).                          \tag{z.11}
 \end{split}
\]
For the first, \(g_L=f_{\operatorname{sym}(LD)}+x^\top L\epsilon\). The first matrix has norm bounded both by \(o(a)\) and \(\delta\), so the preceding covariance error is \(o(\sigma)\) after multiplying. For the second term use (z.7) then (z.8) with the outside matrix L and quadratic \(D/\delta\). The \(j_L\) formula follows from (z.4) and \(\|S-I\|_{\rm op}=O(a^2)\). For the last formula expand \(F=|D|^2+2D:e+|e|^2\). The square error is (z.6); in the cross term write \(T_L^c=a f_L^c+g_L^c\), use (z.8) for \(f_L^c\), and \(\|g_L^c\|_2=o(a)\) since \(|LD|=o(a)\) and \(\|x^\top L\epsilon\|_2=O(a\delta)\).

The ordinary pressure identity \(E(q-1)T_L=-b E N_L\) follows by integrating \(\mathscr D\nu=-q\nu\) against x. Thus \(E[(2a h+F)T_L]=-b E[Y^\top L\nu]\). Substituting \(T_L=a f_L+g_L\) and using (z.10) for traceless L gives the exact identity
\[
 \begin{split}
 0={}&a(b-2a)(1-ab)E g_L+bL_* E j_L-2a E x^\top L B Y\\
    &+2a(1-a^2)E h g_L-2a^2 E h j_L+L_* E F T_L .
 \end{split}
\]
The two terms with leading \(b D^2:L\) and \(-2a D^2:L\) cancel to \(o(a\sigma)\). So do the two mean terms, **before estimating their magnitude**: since \(E f_L=(b-2a)E g_L-E j_L+a(b-a)E f_L=O(a\delta)\) and \(2a Eh+\delta^2=O(a^2\delta^2)\) by §1, we have
\[
 2a(1-a^2) E h\, E g_L+L_*\delta^2 E T_L=o(a^2\delta^2).
\]
Also \(|E h j_L|=O(a\delta^2)\) by (z.5). Divide by \(-2a\) and use (z.9)–(z.11) and the uniformity for every traceless symmetric L. In Frobenius norm this proves
\[
                |(\rho D+D^2)^{\rm tf}|=o(\sigma+\rho\delta).
                                                                    \tag{z.12}
\]
Thus no first-order error independent of the separation \(\rho\) has been spent.

## 5. Stability at the same relative scale

Take a D eigenbasis with eigenvalues \(d_i\), \(z_i=x_i,\ p_i=Ez_i^2,\ f_i=z_i^2-p_i\). The errors below are in the Euclidean norm over **all i**. We have \(p_i=1+O(a^2),\ E z_i^4=3+o(1)\) uniformly by the directional drifts, since \(E\nu_i^2=O(a^2)\) and the fixed directional moments are bounded. We claim
\[
             (E h^c f_i^2)_i=-4(d_i)_i+o(\delta).                  \tag{z.13}
\]
For a unit coefficient vector \(\ell\), \(W=\sum_i\ell_i(f_i^2-E f_i^2)\) has uniformly bounded fixed moments, also with weight \(1+q\), by even Poincaré on powers and stability exactly as in (z.5): use \(|\nabla W|^2\le16\sum_i\ell_i^2 z_i^2 f_i^2\). Therefore by (z.7) we may replace \(h^c\) by \(-f_D^c/2\) at cost \(o(\delta)\). The covariance computation after (z.9) gives
\((E f_D^c z_i^2)_i=2(d_i)_i+o(\delta)\), since \(\|T_D\|_2=O(a\delta)\) by \(|\operatorname{tr}D|=O(\delta)\). This leaves only the fourth Hermite polynomial in \(f_i^2\), whose other nonconstant coefficient is \((6-2p_i) z_i^2\).

In detail, for \(H_*=\sum_i\ell_i\mathsf H_4(z_i)\), with monic probabilists' polynomials,
\[
 \|(\mathscr D+4)H_*\|_2
 =\Big\|\sum_i\ell_i[4b\nu_i\mathsf H_3(z_i)-12\nu_i^2\mathsf H_2(z_i)]\Big\|_2=o(1).
\]
Use Cauchy against the unit vector \(\nu\), then \(E\nu_i^2\mathsf H_2(z_i)^2=o(1)\) uniformly by bounded moments. Integrating against \(f_D^c\) costs \(o(\delta)\), since
\[
 E\nabla f_D\cdot\nabla H_*=
 8\sum_i\ell_i d_i E[z_i\mathsf H_3(z_i)]
    -8E[T_D\sum_i\ell_i\nu_i\mathsf H_3(z_i)]=o(\delta).
\]
This proves (z.13). We also have \((E(F-\delta^2)f_i^2)_i=o(a\delta)\): against W the cross term \(2D:e\) costs \(O(a\delta^2)\), and \(E|e|^2|W|\le\|e\|_2\sqrt{E|e|^2W^2}=o(a\delta)\) by the weighted moments.

Ordinary stability applied to each \(f_i\) reads
\[
 0\ge E[(q-1)f_i^2]+2E[f_i(bz_i\nu_i-\nu_i^2)] .
\]
Expand \(q-Q=2a h^c+F-\delta^2,\ \nu_i=a z_i+Y_i\). Since \(Q=1-ab+O(a^2\delta^2)\), (z.13) gives
\[
 0\ge -2a\rho E f_i^2-8a d_i
        +2(b-2a)E f_i z_i Y_i-2E f_iY_i^2+\mathrm{error}_i,
 \qquad |\mathrm{error}|=o(a\delta).
\]
Indeed the constant \(O(a^2\delta^2)\) repeated in \(d+1\) slots costs \(O(a\delta^2)\). The vector of \(E f_i z_i Y_i\) has norm \(O(\delta)\) by Cauchy. The vector of \(E f_iY_i^2\) has norm \(O(\sigma+a^2\delta^2)=o(a\delta)\): use \(Y_i=d_i z_i+\epsilon_i\), and \(\sum_i E(1+z_i^2)\epsilon_i^2=O(a^2\delta^2)\) by the directional integration by parts of (z.5), summed componentwise. Since \(E f_i^2=2+o(1)\) uniformly and \(\rho=o(a)\), we obtain
\[
              \big\|(d_i+\rho/2)_-\big\|_{\ell^2}=o(\delta).
                                                                    \tag{z.14}
\]
To replace the uniform \(o(1)\) in the \(\rho\)-term use only slots with \(d_i<-\rho/2\), on which \(\rho\le2|d_i|\).

## 6. Rounding is unnecessary

First \(\sigma+\rho\delta=O(a\delta^2)\). Otherwise, pass to a subsequence with the ratio tending to infinity. The omitted trace in (z.12) costs
\(O(a\delta^2+\rho\delta^2)\), so \(|D^2+\rho D|=o(\sigma+\rho\delta)\). By the triangle inequality \(\sigma\sim\rho\delta\); hence all but \(o(\delta^2)\) of the mass \(\sum_i d_i^2\) lies on \(d_i<-3\rho/4\), contradicting (z.14).

Now sample a uniform index i, put \(Z=d_i/(a\delta)\), and pass to a subsequence with \(\rho/(a\delta)\to t\ge0\). The first two moments of Z tend to 0 and 1 respectively since \(|\operatorname{tr}D|=O(\delta)\) and \((d+1)a^2\to1\); its fourth moments are bounded by the just-proved estimate on \(\sigma\). Equations (z.12) and (z.14) give
\[
 E_{\rm index}(Z^2+tZ-1)^2\to0,\qquad E_{\rm index}(Z+t/2)_-^2\to0.
\]
Every subsequential weak limit is therefore supported on the **positive** root of \(Z^2+tZ=1\), because the negative root is strictly below \(-t/2\). The first moment passes to the limit, a contradiction. This completes the claimed structural exclusion.
