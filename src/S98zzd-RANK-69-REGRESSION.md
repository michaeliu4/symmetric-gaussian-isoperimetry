# S98zzd. Normal regression pays for the cubic variance: rank at most 69

**Scope.** At any hypothetical positive maximizing T133 paired-hazard contact with \(b\ge .20\),
\[
                                    n\le69 .
\]
As in S98zzb we use actual dimension-free compact convex winning cores, with ordinary and spare-line stability. This improves that upper bound using S98zzc, not a newly assumed pointwise cap. It does not exclude the pressure interval.

The geometric step is to link the least-squares defects of two different regressions: normal against position, and shape against tangent projection. The odd spectral gap first controls the former, then the Schur complement pays for the latter **out of the slack** of the pressure-dilation bound. Thus the high costs in two different estimates cannot both be attained. This argument uses no commuting assumption on the mean tensors.

## 1. Standing bounds

Suppose \(70\le n=d+1\le74\), using S98zzb for the upper endpoint. R27 gives \(b\le2/\sqrt{71}<.238\). Retain S98zza–b notation
\[
 a=1/Eu,\quad y=a/b,\quad B=ab,\quad Q=Eq,\quad \Lambda=1-B-Q=b^2L,\quad
 D_*=da^2-1+B=V_A+\Lambda,\quad V_A=E|A-a\Pi|^2,
\]
\[
 s=|A|,\quad q=s^2,\quad \theta=\operatorname{tr}(A^3)/q=s\chi,\quad
 T=E\operatorname{tr}A(A-a\Pi)^2/b,\quad j=J(\theta,\theta)/b^2,\quad
 z=E|A^2-\theta A|^2/b^2,\quad r=\sqrt{R/T},\quad l'=L/T
\]
with \(R=T-\kappa\) and zero ratios for \(T=0\). Write
\(S=E\nu\nu^\top,\ P=E\Pi=I-S,\ M=EA,\ F=M+bS=Ex\nu^\top,\ Z=EA^2,\ \Sigma=Exx^\top=P+bF\); here x in matrix formulas denotes position. Put \(X=1-Q=B+\Lambda\).

Use these three pressure intervals and upper bounds on \(B,\mu=Eq\chi/Q\) and the factor \(\sqrt{l'/(1-p_0^2)}\), respectively:
\[
\begin{array}{c|rr|rrr|r}
 &b_0&p_0&B_+&\mu_+&\lambda&g\\\hline
 I&.20&.204&.0286&.315&1.14&.489\\
 II&.204&.22&.0286&.315&1.14&.489\\
 III&.22&.238&.0288&.407&1.213&.482
\end{array}
\]
In I–II use R165 §§1–4 (\(\mu<.314\)), S98zzc (C.1–2), so \(l'\le1.233,\ \Lambda<.015,\ a<.138,\ X<.0436,\ m=Es>.951\). In III use R166 (\(\mu<.396\) in §3), \(l'\le1.385,\ m>.923,\ L<.74\), S80's trace \( (n+1)B\le2+b^2L\), hence \(y<.593,\ a<.131,\ B<.0288,\ X<.071\). In all rows \(y\ge1/2,\ B\ge b_0^2/2,\ a\ge\sqrt{(1-B_+)/73}\). By S80,
\[
 M\succeq g b (I-XS)\succeq g b P:                                 \tag{D.1}
\]
indeed \((2+X)F^2\succeq b(F+FS+SF)\); invert the Lyapunov map \(H\mapsto FH+HF\) (integrate conjugation by \(e^{-tF}\)) and subtract \(bS\). The table has \(g<1/(2+X)\).

## 2. Transfer of the odd index

For all three rows put \(\mathcal U=Z-MP^{-1}M\succeq0\). Its trace is \(\inf_C E|A-C\Pi|^2\). In I–II put
\[
 Z_0=S-bSF^{-1}S,\qquad \mathcal R=Z-Z_0,\qquad C_\nu=S-F\Sigma^{-1}F .
\]
We have
\[
             0\preceq\mathcal U-\mathcal R\preceq C_\nu,\qquad
             \mathcal R\succeq .06 C_\nu .                          \tag{D.2}
\]
For the first, \(Z_0^{-1}=S^{-1}+bM^{-1},\
Z_0^{-1}M=S^{-1}F,\ P-MZ_0^{-1}M=\Sigma-FS^{-1}F\).
Thus by block inversion \((Z_0-MP^{-1}M)^{-1}=C_\nu^{-1}+bM^{-1}\), first adding the same \(\epsilon I\) to P and \(\Sigma\) to avoid singular Schur complements, then passing to zero. For the second, the form \(E|\nabla h|^2-Eh^2\) on \((\nu,x)\) has blocks \(Z-S,-bS,-bF\). By S98zzc the first n odd modes have eigenvalues below one, and the remaining ones exceed 1.06. Position spans a negative n-space, so for each e there is a vector v such that \(h=e\cdot\nu+v\cdot x\) has no first n modes. Its form is at least \(.06 Eh^2\ge .06 e^\top C_\nu e\), and at most \(e^\top\mathcal R e\) by maximizing over v (cf. Reflections R145).

For any \(D\prec M/b\) define
\[
 \mathcal K(D)=(M(M-bD)^{-1}M-M)/b=D+bD(M-bD)^{-1}D .
\]
Then \(\mathcal K(Z_0)=S\) and the inverse tangent gives
\(\mathcal K(Z)-S\succeq FM^{-1}\mathcal R M^{-1}F\).
Here \(M^2\preceq S\preceq1.046M\): the lower inequality follows by \(FS^{-1}F\preceq\Sigma\), i.e. \(MS^{-1}M\preceq P-bM\preceq I\); the upper uses \(S\preceq .85 F\) in S98zzc. Also \(.096I\preceq M\preceq.518I\) by R165 and \(M^2\preceq Z\prec.268 I\). In these bounds
\[
                   \operatorname{Sym}(SM^{-1})\succeq .04 I .
\]
Indeed let \(\alpha=.096,\ \beta=.518,\ c=1.046\). For a unit v with \(m_v=v^\top Mv\), sandwich \(2S-M^2-cM\) between \(\pm(cM-M^2)\). By Cauchy and \(M^{-1}\preceq((\alpha+\beta)I-M)/(\alpha\beta)\),
\[
 2v^\top SM^{-1}v\ge c+m_v-
 \sqrt{(cm_v-m_v^2)[c(\alpha+\beta-m_v)/(\alpha\beta)-1]} >.08 .
\]
The squared difference \(\alpha\beta(c+m_v-.08)^2-(cm_v-m_v^2)[c(\alpha+\beta-m_v)-\alpha\beta]\) is convex on the interval and is \(>.00229\) at .18 with derivative between −.00029 and zero there.

Therefore \(\operatorname{tr}(\mathcal K(Z)-S)\ge1.008^2\operatorname{tr}\mathcal R\). As in T134 §3,
\[
 (1-B)^2\operatorname{tr}(\mathcal K(Z)-S)
 =b\operatorname{tr}(Z-aM)(M-bZ)^{-1}(Z-aM)-\Lambda
 \le b^2[T/(1-.85p_0)-(1-B^2)L].
\]
Indeed \(Z-aM=(1-B)Z-a(M-bZ)\), and \(\operatorname{tr}(M-bZ)=(1-B)^2/a+b\Lambda\); expansion gives the exact \(-\Lambda\) on the first line. For the inequality weaken this to \(-(1-B^2)\Lambda\) and use \(Z\preceq.85 M\) and Schur \(\operatorname{tr}(Z-aM)M^{-1}(Z-aM)\le bT\). Combining this with (D.2),
\[
 \operatorname{tr}\mathcal U/b^2\le18.5(l_{\max}T-L),\qquad
 l_{\max}=1.211\text{ in I},\quad 1.232\text{ in II},              \tag{D.3}
\]
since \(l_{\max}\ge1/[(1-.85p_0)(1-B_+^2)]\) and
\((1+1/.06)/(.9714\cdot1.008)^2<18.5\).

## 3. The complementary variance and angular cost

Let \(\mathcal B=A+\theta\nu\nu^\top,\ C_A=E\mathcal B,\ V=E|\mathcal B-C_A|^2/b^2\). We have
\[
 \operatorname{tr}\mathcal U/b^2\le V\le v_0 T,\qquad
 v_0=4.1,\ 4.1,\ 4.4 .
\]
The first follows by testing the regression with \(C_A\), since \(A=\mathcal B\Pi\). In I–II the second is S98zzc §1. For III the trace gives \(D_*\le (2y-1)(1-B)+B L<.207\) by \(y<.593\). Thus, using S98zz §2 and R166,
\[
 |C_A|^2\le1+(2.823-.5).238^2<1.132,\quad
 a\operatorname{tr} C_A\ge1-.238^2/(4m^2)>.983,\quad
 |C_A^\circ|^2<1.132-.983^2/(1.207+.019)<.587^2,\quad
 \operatorname{tr} C_A/n<.136 .
\]
Repeat S98zzb §2: the scalar comparison with \((w,c_0)=(2,1.611)\) gives \(j\le2.66T,\ j_B\le3.66T+.0288V\) by setting z zero, since
\[
 (\sqrt{2.66}-.42r)^2-2[1.611(1-r^2)+.238(1.385+1.213r)]/1.7025>.027,
 \qquad .42>\mu_+/\sqrt{1-.238^2}.
\]
At \(V=4.4T\) the right side of (161.2) is then below \(8.66T\) with slope below .05 thereafter; as usual the case \(T=0\) follows directly.

In both angular uses of (A.2), improve the \(p_0 H(r)\) term in Z there to \(.82p_0H(r)\). Indeed both centers \(c'=\mu,\ E(s\chi)/m\) are at least .095: \(H_{\rm mean}\chi\ge s\) for \(H_{\rm mean}=u-b\), so Cauchy gives \(\mu\ge a m^3/[(1-B)Q]\) and \(E(s\chi)/m\ge a m/(1-B)\). For III use \(\sqrt{.9712/73}\ .923^3/.9758^2>.095\), and for I–II use \(a\ge\sqrt{.9714/73},m>.951\). Consequently \(\chi(\chi-c')^2\le\max((1-c')^2,4(c')^3/27)<.82\). In the R162 ground calculation use
\[
 s^3\chi(\chi-c')^2\le1.25 q(\chi-c')^2+.82(s-t)^2(s+t),\qquad t=\sqrt{1-B}.
\]
As in R171 §1 the s-center first bounds its own second moment using \(J\ge2\|\cdot\|_2^2\) for mean zero, the q-center minimizes that second moment; thus this replacement is valid at both centers.

Put \(l_0=.990,1.012,1.385\) in the three rows and \(w=(l'-l_0)_+\), \(\hat l=l_0+w\). Then \(0\le w\le .222\) in I–II by (D.3), whereas \(w=0\) in III. We have simultaneously
\[
 L\le\hat l T,\qquad \operatorname{tr}\mathcal U\le b^2(v_0-18.5w)T.
\]
This uses \(18.5(l_{\max}-l_0)<4.1\) in each of I–II. Write
\[
 H(r)=\hat l+\lambda r,\quad \widehat Z(r)=2.198(1-r^2)+.82p_0H(r).
\]
With \(\tau=.418\), the same derivation as S98zzb §1 gives
\[
 D_*\ge 6.4\tau\left[1-B_+\hat l-\frac{\tau\widehat Z(r)}2
 -\frac{p_0^2\hat l}{\tau(2-1.25p_0)}-p_0\mu_+\lambda r\right]T+b_0^2\hat l T
 \ \ge C(r,w)T\ge(f-c_1w)T,
\]
since the combined \(l'\)-coefficient is negative. Here \(C(r,w)=c_2-c_3r+1.228r^2-c_1w\), with coefficients by substitution and completing the square:
\[
\begin{array}{c|rrrr}
 &c_2&c_3&c_1&f\\\hline
 I&1.166&.303&.283&1.147\\
 II&1.127&.327&.316&1.105\\
 III&.960&.447&0&.919
\end{array}
\]

## 4. Cubic with the matrix regression instead of axiswise centering

Put \(W=P^{-1/2} M P^{-1/2}\succeq gb I\). We use
\[
             \operatorname{Sym}(MP^{-1})\succeq gb I .             \tag{D.4}
\]
For I–II let \(N=P^{-1}-I,\ \Delta=M-gb(I-XS)\succeq0\).
Then \(\operatorname{Sym}(\Delta(I+N))\succeq-N\Delta N/4\) by completing a square. This is absorbed by the surplus \(gb(1-X)N\), since \(\|N\|\le.33/.67,\ \|\Delta\|\le.518,\ gb(1-X)>.093\). In III a simpler procedure suffices: only the direct \(V\) bound is needed. Use the original axiswise proof in S98zzb §3 with \(g=.482\), without invoking (D.4) there.

In I–II, Schur gives
\[
 E\operatorname{tr} A^3\ \ge\ \operatorname{tr}(ZM^{-1}Z)
 \ \ge\ \operatorname{tr}(P W^3)+2gb\operatorname{tr}\mathcal U ,
\]
by expanding \(Z=MP^{-1}M+\mathcal U\) and using (D.4). Its lower moments are \(Q=\operatorname{tr}(PW^2)+\operatorname{tr}\mathcal U,\ E\operatorname{tr}A=\operatorname{tr}(P W)\). Thus the tangent trace of \((A-gb\Pi)(A-ca\Pi)^2\) in expectation is at least
\(\operatorname{tr}[P(W-gbI)(W-caI)^2]-(2cy-g)b\operatorname{tr}\mathcal U\), and the trace term is nonnegative. As in S98zzb §3 this yields, for both methods,
\[
 c^2gD_*\le (c-1)^2(1-B)(y-g)
    +T+[(2c-2)y+g]\Lambda+(2cy-g)b^2(v_0-18.5w)T.
\]
Choose \(c=2.55,2.55,3.35\), respectively. Define
\[
 K=.98(c-1)^2,\qquad
 J_0(w)=1+B_+[(2c-2)\hat l+2c(v_0-18.5w)]+g[p_0^2\hat l-b_0^2(v_0-18.5w)],
 \quad G(w)=c^2g-\frac{J_0(w)}{f-c_1w}.
\]
Hence \(G(w)D_*\le K(y-g)\). In the first two rows G is increasing and convex since \(G'(0)>0,\ c_1\ge0\).

The bounds used in the conclusion are
\[
 y<y_0,\qquad (i+5.8w)D_*\le1,\qquad \delta=x/b-y>\delta_0,         \tag{D.5}
\]
where x now denotes the T133 inverse reference radius, \(x/b\ge1-.913p_0^2\) by S98zza §1:
\[
\begin{array}{c|rrr}
 &y_0&i&\delta_0\\\hline
 I&.660&4.35&.301\\
 II&.643&4.67&.312\\
 III&.585&5.79&.363
\end{array}
\]
Indeed \(D_*\ge d_0(y)=69b_0^2 y^2+b_0^2 y-1\), and \(G(0)d_0(y_0)-K(y_0-g)>.00035\) in all rows with positive derivative in y thereafter. With \(k_0=1/d_0'(y_0)\) we have \(y\le y_0+k_0(D_*-d_0(y_0))\); substitute in \(G(w)D_*\le K(y-g)\). The ratios
\[
 \frac{G(0)-Kk_0}{K(y_0-g-k_0d_0(y_0))}
  >4.379,\ 4.724,\ 5.865,\qquad
 \frac{G'(0)}{K(y_0-g-k_0d_0(y_0))}>6.20,\ 6.93
\]
respectively (the second only for I–II) give (D.5).

## 5. Last comparison

Use (B.1) of S98zzb with these adjustments:
\[
\begin{array}{c|rr}
 &f_*&\beta\\\hline
 I&.111&.152\\
 II&.109&.148\\
 III&.106&.143
\end{array}
\]
For ease of verification, at \(a=.138,b=.238\) the two gamma expectations bounded in S98zy §1 are \(<.449,.289\), using the exact unweighted gamma moments \(E\sqrt{u/2}=3\sqrt\pi/(4\sqrt{2R}),\ E\sqrt2 u^{3/2}=15\sqrt{2\pi}/(8R^{3/2}), R=1+q\), so \(\nu\in[0,.23]\). Here \(\nu\) denotes the slope in (B.1), not the unit normal. The three lower estimates in S98zza §3 evaluated with \(a=.138\) give \(f_1>.11166,.10931,.10673\); the negative q derivative lower bounds are \(>.15258,.14830,.14365\), and the half second derivative in c exceeds \(-.101\). For the tangent comparison use \(.138+.252\cdot.138<.173\), and \(.812/3+.138\cdot2/27<.288\) on the tail. These are ordinary elementary endpoint checks (or use \(3.14159265<\pi<3.14159266\) and degree seven lower Taylor for \(e^{-v}\) through .44). Since \(1/2\le y<1\), the same radius substitution applies. Consequently
\[
 \begin{split}
 \delta[(1-b^2)f_1+b(\beta-.101\delta)]
 &\le[D(x)-D(a)]/b\\
 &\le f_1\left[\nu T+\frac{1-\nu}{1-B}
    \left(\sqrt{V_A z}+\tfrac b2\sqrt{Lj}\right)\right]+b(.183L+.173 h).
 \end{split}
\]
We have \(T\le1/[(i+5.8w)C(r,w)]\), and
\[
 h\le H(r)T+.027.
\]
Indeed use \(h=H_*+y[1-m+\Lambda/(1+t)]\), \(1-m=(B+b^2(L+\operatorname{Var}s/b^2))/(1+m)\), \(\operatorname{Var}s/b^2\le 2.46T,\ t>.98\). The latter two inequalities follow by R162 §1, since \(B\le.0288\) and \(\big(\sqrt{1.385}+1/\sqrt{1-.238^2}\big)^2/2<2.46\). The separate upper bounds \(T\le1/[i(f-.222 c_1)]\) give \(<.213,.207,.188\), respectively. With \(m>.951,.951,.923\), using \(y_0\) and \(\hat l\le1.233,1.233,1.385\), these give the claimed .027.

Set \(\tau=.37\), and as in S98zzb §5 use the retained \(\hat l\) to obtain
\[
 \sqrt{V_Az}+\tfrac b2\sqrt{Lj}\le D_* /(6.4\tau)+P_1(r,w)T,\qquad
 P_1=\frac{\tau\widehat Z(r)}2+
       \frac{p_0^2\hat l}{4\tau(2-1.25p_0)}
       +\frac{p_0\mu_+\lambda r}2-\frac{b_0^2\hat l}{6.4\tau}.
\]
Here \(P_1<.47\) by the vertex test; the upper coefficient of \(f_1\) is \(<.23\) by (D.5), \(T\le.213\), while the lower exceeds .28. Thus \(f_1\) can be replaced by \(f_*\); use \(b_0,p_0\) at the favorable endpoints and monotonicity in \(\delta\le.5\) to replace \(\delta\) by \(\delta_0\).

For an explicit scalar check set \(i_w=i+5.8w\). Multiplying the lower minus upper bound by \(C(r,w)i_w\), the following expression must be nonpositive:
\[
 \begin{aligned}
 &\left[
  i_w\{\delta_0[(1-p_0^2)f_*+b_0(\beta-.101\delta_0)]-.173 p_0\cdot.027\}
       -\frac{f_*(1-\nu)}{(1-B_+)6.4\tau}
   \right] C(r,w)\\
 &\qquad-
   f_*\left[\nu+\frac{1-\nu}{1-B_+}P_1(r,w)\right]
       -p_0[.183\hat l+.173 H(r)] .
 \end{aligned}
\]
This is affine in \(\nu\) and concave in w. At \(\nu=0,.23\) and \(w=0,.222\) (III: \(w=0\) only), division by the positive constant \(i_w\) gives a quadratic in r. Checking its constant term minus its linear coefficient squared over four times the positive quadratic coefficient gives the following **lower** bounds, in the order \(\nu=0,.23\):
\[
\begin{array}{c|rr|rr}
  &\multicolumn{2}{c|}{w=0}&\multicolumn{2}{c}{w=.222}\\\hline
 I &.00170&.00140&.00657&.00625\\
 II&.00230&.00196&.00591&.00554\\
 III&.00194&.00142&-&-
\end{array}
\]
(The leading coefficients all exceed .044.) This contradiction proves the bound. Only elementary constants and endpoint quadratics are used; no sampling or interpolation across untested ranks is required.

**Independent checks.** Rank and Reflections independently cold-read the analytic arguments, including the noncommuting Schur transfer, odd index, tilted gamma moments, and shifted cubic. The coordinator independently replayed all ten exact scalar endpoint rows; the minimum is greater than .00140230. The trace equality above includes the corrected exact −Λ term; its weakening to −(1−B²)Λ leaves every claimed consequence unchanged.
