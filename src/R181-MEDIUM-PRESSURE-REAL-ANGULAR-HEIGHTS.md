# R181. Real-angle contacts up to .38 and outer height to .50 at b≤.10

Use R180's T133 hypotheses and notation at \(b\le.10\), with \(a\) the real angular argument, \(q=a^2\), \(t=s/\sigma_a\). For \(a\in[.10,.30]\) and \([.30,.38]\), respectively, one has
\[
 \begin{split}
 4(1-Y_a(s))&\ge 4(1-Z_a)+d_a \delta_a/g(t),\\
 d_a&\in 1+[.010,.132]q,\quad 1+[.011,.135]q
 \end{split}
\]
with exactly the previous R171/R172 and G142 denominator pairs, i.e.
\[
 g(t)=1+m(t-1)+n(t-1)^2,\quad (m,n)=(.785,.330),\;(.805,.320),
\]
or the same g on \(t\ge1\), with
\[
        g(t)=1+m(t-1)+.320(t-1)^2+c(1-t)^3-d(1-t)^4
                 \quad (t\le1),\qquad
 (c,d)=(.082,.030),\;(.110,.045).
\]
The usable heights \(4(1-Z_a)\) are at least \(.26(a-.10)^2\) on \([.10,.30]\), \(.30(a-b)^2\) on \([.30,.38]\) and \(.295(a-b)^2\) on \([.38,.50]\). This is only a radial-kernel statement.

## 1. Paying the exterior secant curvature

The first height is R180. On the outer two intervals use G142 §3 with the following refinement. In T131 §B,
\[
 -D''(\xi)\ge .291\langle h\rangle
 \ge .291\int_0^\infty\frac{t^4 e^{-t^2-bt}}{2(1+.8\xi t)^3}\,dt
 \ge .291\,\frac{1.329}4\,\frac{e^{-.1505}}{(1+.8\xi\cdot1.505)^3}.
\]
Indeed use \(2\langle g^2\rangle\le (5/4+3b\sqrt5/4)\langle h\rangle\), Jensen under \(4r^3 dr\) on the positive \(r^3\) part of h, \(\Psi\le t^2+bt\), then Jensen under the normalized \(t^4e^{-t^2}\) law whose mean is below 1.505. Thus take \(-D''\ge h_0=.026,.019\) through \(\xi=.38,.50\), respectively.

As in G142, the upper active pressure abscissa \(\xi_*\) is below b. The affine secant for the total pressure integral, divided by \(\sqrt\pi e^{L(\xi_*)}\), is at least \(1-.0842b^2-.1693b(\xi-b)\) at \(\xi=\xi(a)\), since \(1/(12(1-b\xi_*))\le.0842\) and the slope loss is at most \((2-b\xi_*)\xi_*/[12(1-b\xi_*)^2]\le.1693\xi_*\); use monotonicity in \(\xi_*\) through b. In the bound for the actual normalized total integral, use \(L'\le.000088\) and T131 to obtain
\[
 1-a^2/12+7a^6/360+a^4/288+.000088a .
\]
Recall \(a-.5ba^2\le\xi(a)\le a-.49ba^2\). The D secant gap is at least \(h_0(\xi-b)^2/2\). Combining the gaps by the actual positive weights gives
\[
 4(1-Z_a)\ge 4(.564-.501b)1.772
 [a^2/12-7a^6/360-a^4/288-.000088a-.0842 b^2-.1693 b(a-.49ba^2-b)]
 +1.998b h_0(a-.5ba^2-b)^2 .
\]
After subtracting the two required outer heights, the respective Bernstein minima over the indicated intervals, degrees \((3,6)\) in \((b,a)\), exceed .000138 and .000219. Also \(Z_a\ge1-q/12\) through .50 by comparison in R180 with the upper active node (monotone L,D).

## 2. Slope and pressure signs

Use R168 §1 with \(1\le u=1/\sigma_a\le1.020,\ \tau\le.51,\ (u-1)^2/(u+1)^2\le .000625q,\ 0\le D_1\le .52(a+b)\) for its version of \(D_1\). The coefficient from the lower bound for the gamma ratio is \(.104,.1018\) by R171 and G142. Thus on the two intervals \([l,h]\), with \(Q=.09,.145\) respectively, and \(m_0=.104,.1018\),
\[
 \begin{split}
 \frac{d_a-1}q&\ge m_0(1-Q/12)-1/12-.000625
   -.10(1/12+.000852/l^2)\cdot.52(h+.1)
   -4.08\cdot.1001\cdot.025\cdot.51 h ,\\
 \frac{d_a-1}q&\le1.020/8+.0000852\cdot.52(l+.1)/l^2
      +4.08\cdot.1001(.016+.20 Q\cdot.51) h .
 \end{split}
\]
Here \(T_2(u)\le.016\) on this u range by its formula and the R171 remainder is unchanged. The lower bounds exceed .0141 and .0123, and the upper bounds are below .1315 and .1325. In particular \(e=4(bZ_a-\gamma)/(bd_a)\) lies in \([-.04,.005]\) or \([-.053,.005]\).

For the exact contact use R168's polynomial \(\mathcal H\). For the quadratic denominators, take the same separate endpoint minima in \(q,b^2,e,b^2e\), using \(q\in[0,h^2],\ b^2\in[0,.01]\), with \(u_0=1-\sigma^2\in[0,.10h]\), the stated e intervals, and the same degrees \((16,5)\) on the left, ordinary powers of \(t-1\) and degree 5 in \(u_0\) on the right. The left/right minima exceed \((.0371,.1580),(.0437,.1307)\).

For the quartic pieces exploit the correlation that \(b^2=B u_0\) with \(0\le B\le1.018\) or \(.343\), respectively, by \(B=bu/a\). Use \(q\in[l^2,h^2]\), the same e intervals, Bernstein degrees \((22,6)\) on the four consecutive t quarters and the whole \(u_0\) interval. Take the lower endpoints termwise for q and e, and jointly for the B and Be terms (minimum of zero and the two e-endpoint sums at maximal B). The resulting coefficient minima exceed
\[
 (.00654,.00703,.01020,.01056),\qquad
 (.00504,.00822,.01702,.01757).
\]
The B bound for the first row uses \(u\le 1.0152\) there. All signs above use the R168 binomial rule. Hence strict decrease holds on each piece. As in R172 the joined quotient is twice continuously differentiable because its numerator vanishes at one, so the R159 criterion gives both claimed contacts.