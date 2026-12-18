# S98zzg. Transporting the dilation tilt through the tangent field

**Scope.** In the T133 contact hypotheses of S98zzf with \(.20\le b\le.22\), write \(R,\Lambda,L,T\) as in S98zze–f. Then
\[
 \boxed{\quad L\ge.001 \quad\Longrightarrow\quad
     R>.26\Lambda,\quad L<.952T,\quad
     \text{B146 direction factor}>1.1147.\quad}
\]
This uses S98zzf §1 and its angular argument, not its relative conclusion at \(L\ge.10\). It is a conditional price, not an exclusion. There is no new numerical spectral calculation. The mechanism is an odd tilt including **half the tangential displacement**, with a mixed term controlled by the Jacobi drift of the affine normal test.

## 1. The odd price

Retain S98zzf notation and put \(X=x-u\nu,\ l=p-1,\ p=au,\ h=|\nabla\log p|^2,\ t=a^2|x|^2,\ \epsilon=a^2,\ \delta=da^2\) with \(d=n-1\) the tangent dimension. For an odd vector field f set \(P_f=Ef\nu^\top\). By S98zze §1
\[
 \mathcal B(f,f)=E(|\nabla f|^2-|f|^2)+b\operatorname{tr}(P_f F^{-1}P_f^\top)\ge0
\]
with ambient component derivatives. Here \(\mathcal B(\nu,\nu)=R\). Take
\[
                    f=-l(\nu+a X/2).
\]
We will prove \(R>.26\Lambda\) by Cauchy for \(\mathcal B(\nu,f)\).

For any \(f=v(p)\nu+a\eta(p)X\) one has exactly
\[
 E(|\nabla f|^2-|f|^2)
   =E\{[2p^2(v'-\eta)^2-(pv'-v)^2+p^2(t-p^2)\eta'^2]h-Bv^2/p\}.       \tag{G.1}
\]
Indeed write \(w=v-p\eta\), so \(f=w\nu+a\eta x\). The pure costs are \(E[|\nabla w|^2+(q-1)w^2]\) and \(E[t|\nabla\eta|^2-Bp\eta^2]\), while the cross term is \(2E[\nabla(pw)\cdot\nabla\eta-Bw\eta]\) by \((\mathscr D+1)x=b\nu\) and \(\nu\cdot\nabla x=0\). By the support drift \(E(q-1)w^2=E[(2pww'-w^2)h-Bw^2/p]\). Collect terms using \(w'+p\eta'=v'-\eta\). For our field the square bracket becomes
\[
                   \Phi(p,t)-1,\qquad
     \Phi(p,t)=p^2(18-12p+p^2+t)/4 .
\]

Suppose \(L\ge.001\) and \(\rho=R/\Lambda\le.26\). Use three ranges of L in the following order throughout:
\[
 [.001,.01],\qquad [.01,.05],\qquad [.05,\infty).
\]
In these ranges respectively we may take \(\tau=.085,.130,.154\) in both \(bS\preceq\tau F\) and \(bZ\preceq\tau M\). Indeed the third holds by S98zzf §1, and
\[
 \|C-aI\|_{\rm op}\le \sqrt{1.26 L/.480}
\]
by \(F\succeq M\succeq .480 b I\) and \(b\,\operatorname{tr}(C-aI)F(C-aI)^\top=(1+\rho)\Lambda\). Thus \(S\preceq cF\) with \(c=.22+\sqrt{1.26 L/.480}\) on the first two ranges, by similarity of C and \(F^{-1/2}SF^{-1/2}\). As \(Z_0=(S^{-1}+bM^{-1})^{-1}\preceq cM\) and \(Z=Z_0+\mathcal R\preceq Z_0+\rho\Lambda I\), use \(\tau\ge .22[c+.22(.26)L/.480]\) there.

## 2. A radial product and the pure cost

At every \(y=a/b\in[.5,1]\), the S98zze §2 recurrence and R173 give
\[
              Et^{21}<1\,600\,000,\qquad Et^{21}/\epsilon<52\,000\,000.
\]
Here are details to make the common tail transparent. Bound the moment by
\[
 P(\delta,\epsilon)=1.3784
       \prod_{j=1}^{20}\frac{\delta+2j\epsilon}{1-.0484/(8j)} .
\]
For \(y\le.8\) take \(\delta\le1.33,\ \epsilon\le.030976\), giving \(P<869000\). After division by \(\epsilon\), convexity suffices with the additional endpoint \(P(1.33,.01)<7496\). For \(y\ge.8\) take \(\epsilon_+=.0484(1.8y-.8)\) by the secant. The two R173 affine bounds of respective slopes \(-.85,-1.83\) imply
\[
 \delta\le1.272-\sigma(y-.87),\quad
 \sigma=\frac{\sum_{j=1}^{20}(.17424j)/u_j}{\sum_{j=1}^{20}1/u_j}
 \in(1.61,1.62),\quad u_j=1.272+2j(.0370744).
\]
Indeed at .87 both lines are at most 1.272. Thus \(\sum(\delta+2j\epsilon_+)/u_j\le20\); by AM–GM \(P(\delta,\epsilon_+)\le P(1.272,.0370744)<1548000\). For the divided product again bound at \(.01,\epsilon_+\), using \(\epsilon_+\ge.030976\).

For the three ranges use \(J=3.6,3.2,3\) respectively. Then
\[
 \Phi(p,t)\le C_J+\tfrac12(t-J)_+^2,\qquad C_J=3.453,\ 3.242,\ 3.140.
\]
For \(0\le p\le2\) optimize over t without the support constraint. The maximum of the difference is bounded by \(p^2(18+J-12p+9p^2/8)/4\), whose maximum occurs at the smaller root of \(9p^2-72p+72+4J=0\), giving the displayed constants. For \(2\le p\le2\sqrt{J/3}\) the same quartic is decreasing. For \(p\ge2\sqrt{J/3}\) the best \(t\ge p^2\) is \(p^2\); the difference \((p^2-J)^2/2-\Phi(p,p^2)=3p^3-(4.5+J)p^2+J^2/2\) increases from at least its value at 2, which exceeds \(-2\).

Write \(A_1=E[t(t-J)_+]/\Lambda,\ A_2=E[t(t-J)_+^2]/(\epsilon\Lambda)\). By the moment estimates above,
\[
 A_1\le \frac{1600000(J/19)}{\Lambda(20J/19)^{20}},
 \qquad A_2\le \frac{52000000(J/9)^2}{\Lambda(10J/9)^{20}},
\]
by the scalar maxima as in S98zze. Use \(h\le t/\epsilon,\ Eh\le\Lambda,\ E l^2\le\Lambda/2\). For the regression correction apply \(F^{-1}\preceq(\tau/b)S^{-1}\), so its cost is \(\le\tau E|f|^2=\tau E[l^2(1+(t-p^2)/4)]\). On \(t\ge J\) one has \(l^2\le t\). Altogether
\[
 \frac{\mathcal B(f,f)}{\Lambda}
 \le C_J-1+\frac{A_2}2+\tau\left(\frac{1+J/4}2+\frac{A_1}4\right)
 <2.630,\ 2.440,\ 2.326                                                   \tag{G.2}
\]
respectively by \(\Lambda\ge.04 L\). Specifically \((A_1,A_2)\) are below \((.02033,.18918),(.01906,.15762),(.01299,.10073)\).

## 3. Drift of the affine normal test

Use the angular quantities \(g,s,\Gamma,D_0,W\) of S98zzf §2 and \(C_0=C-aI\); in particular \(s=-b E l g/\Lambda\). We first record
\[
             s<.147,\quad .186,\quad .205                                \tag{G.3}
\]
in the respective ranges. Indeed in that section use the current \(\tau\) and \(D_0\le1.26\). Its scalar \(d_g=-b E qg/\Lambda\) satisfies
\(d_g\le\Gamma+.0338(.26)\) since \(B\le.0484\). Thus \(d_g<.203\), and (F.1) gives \(b^2 W/\Lambda\le1.5\tau(D_0-\Gamma)\) as before. Therefore
\[
 (2+\sqrt2)s\le1.26\tau+.0338(.26)+\sqrt{1.5\tau(1-\tau)1.26},
\]
which proves (G.3). We need a small refinement only in the last range. If \(\xi=\sqrt{2 E l^2/\Lambda}\ge.93\), then \(s<.18\). Otherwise, assuming \(s\ge.18\) under this condition, Cauchy gives \(b^2Eg^2/\Lambda\ge2(.18)^2\). Use just the form half of the angular comparison:
\[
 2s\le d_g+\sqrt{(1-\xi^2)b^2\mathcal Q(g)/\Lambda}
 \le .154(1.26)+.0338(.26)+
 \sqrt{(1-.93^2)\left[1.5(.154)(1-.154)1.26-2(.18)^2\right]}<.3594 .
\]
For the second inequality the upper bound before substituting \(\Gamma=.154D_0\) increases with \(\Gamma\), since
\(1.5(.154)(D_0-\Gamma)-2(.18)^2>.13\). This proves the refinement.

Because \(E(q-1)l=\Lambda\) and \((\mathscr D+q)\nu=0\), we have
\[
 \mathcal B(\nu,f)=-\Lambda+bE f^\top C\nu.
\]
The key identity for the second term is
\[
 2 E l\,x^\top C\nu
 = E l[2A:C+b\nu^\top C\nu]-(\Lambda+R).                                \tag{G.4}
\]
Indeed \((\mathscr D+1+q)(x^\top C\nu)=2A:C+b\nu^\top C\nu\); pair with l and use \(\mathscr D p=(1-q)p-B\). The remaining constant expectation is \(E(q-1+B)x^\top C\nu= B\operatorname{tr}CF-b\operatorname{tr}CS=-(\Lambda+R)\), since \(E qx\nu^\top=F-bS\). No symmetry of C is used. Rewriting \(f=-l(\nu+aX/2)\) and substituting (G.4) now gives
\[
 \frac{2b E f^\top C\nu}{\Lambda}
 =(1+B/2)s+
    \frac{bE l^2\nu^\top C_0\nu}{\Lambda}
   -\frac{abE l A:C_0}{\Lambda}
   +\frac B2 D_0.                                                       \tag{G.5}
\]
The scalar shifts in the two middle terms cancel because \(H=u-b\).

To bound the first middle term on the first two ranges use the operator bound on \(C_0\) from §1. On the last range \(\operatorname{Sym}C\preceq.851 I\): the condition number of F is at most \(.483/(.846\cdot .096)<6\). Sandwich \(2S-.70F\) between \(\pm .70F\) and pair with \(v,F^{-1}v\) for any unit v. Then
\(v^\top Cv\le(.70/2)[1+\sqrt{(v^\top Fv)(v^\top F^{-1}v)}]\le(.70/2)(1+7/(2\sqrt6))<.851\)
by the reciprocal secant. As \(a\ge.10\) these estimates yield respectively
\[
        b E l^2 \nu^\top C_0\nu/\Lambda\le m_0\xi^2,\qquad
                         m_0=.018,\ .040,\ .083.
\]
For the second middle term use \(E l=0\) and
\[
 E|A-M|^2\le Q-(1-B)^2/(na^2)
 \le 1-B-\frac{(1-B)^2}{1.33+.0484}<.296 .
\]
Thus, since \(\|C_0\|_F^2\le D_0\Lambda/(.480 b^2)\),
\[
       ab|E l A:C_0|/\Lambda\le .22\sqrt{.296(1.26)/.960}\ \xi
                               <.1372\,\xi
\]
(with non-strict inequality at zero). Consequently
\[
 \frac{b E f^\top C\nu}{\Lambda}
 \le \frac{1.0242\,s_+ +m_0\xi^2+.1372\xi+.0242(1.26)}2
 < .1682,\ .1991,\ .2200                                               \tag{G.6}
\]
respectively, with \(s_+=\max(s,0)\). Use (G.3) and \(\xi\le1\) for the first two; for the third take \((s_+,\xi)\le(.205,.93)\) or \((.18,1)\).

By Cauchy, (G.2) and (G.6) imply
\[
 \rho\ge \frac{(1-b E f^\top C\nu/\Lambda)^2}{\mathcal B(f,f)/\Lambda}
 >\min\left\{\frac{.8318^2}{2.630},\
              \frac{.8009^2}{2.440},\
              \frac{.7800^2}{2.326}\right\}>.261,
\]
contrary to \(\rho\le.26\). The denominator is positive by the nonzero mixed form. Use S98zzf §4 with \((1-B)\ge.9516\); specifically \(\sqrt{1+.9516^2(1.015)^2(.26)}>1.1147\) and \([.846(1+.9516^2(1.015)^2(.26))]^{-1}<.952\). This proves the stated consequences without asserting any pressure exclusion.
