# S98zzzx. A physical tangent cubic at large essential rank

**Statement.** In the smooth compact convex essential positive T133 contact setting at the **15/16** tie (as T215–217, ordinary even stability), write \(n=d+1\). For **all \(39\le d\le47\)** simultaneously,
\[
 D=da^2+ab-1<.185,\qquad Z\preceq.68M,\quad L<1.22T,\quad \mu<.26 .
\]
Here \(a=1/E u,\ .2591=b_-<b<.26195<p=.262,\ .2495<x_{\rm ref}<.2581,\ a<x_{\rm ref}\). In particular \(x_{\rm ref}-a>.424 D\), incompatible even with \(x_{\rm ref}-a<.414D\) under the stated hypotheses. This gives a high-rank exclusion **when paired with that external reference-price bound** (V226). The cubic itself needs no moving-frame tests, regularity beyond the cited contact assumptions, or pressure integration over a split into cells.

Use the notation of T215:
\[
 \begin{gathered}
 B=ab,\ y=a/b,\ q=|A|^2,\ \Lambda=1-B-Eq=b^2 L,\ X=B+\Lambda,\ 
 bT=E\operatorname{tr}A(A-a\Pi)^2,\quad
 \mu=Eq\chi/Eq,\quad \chi=\operatorname{tr}(A/\sqrt q)^3,\\
 M=EA,\ N=E\nu\nu^\top,\ P=I-N,\ Z=EA^2,\ F=M+bN,\ \Sigma=P+bF,\\
 \mathcal R=Z-N+bNF^{-1}N,\quad \mathcal U=Z-MP^{-1}M,\quad
 R=\operatorname{tr}\mathcal R,\quad U=\operatorname{tr}\mathcal U,\quad \Gamma=R+\Lambda .
 \end{gathered}
\]
We use \(D>0,T>0\) as usual (otherwise round). In particular \(\mathcal R\succeq0,\ 0\preceq\mathcal U\preceq3\mathcal R\) from T212–213 as in T215 §1, since \(.772-.00575d>1/2\).

## 1. A cubic obstruction from an isometric defect

Let \(\operatorname{Sym}(MP^{-1})\succeq gb I\), \(0<g\le y\). Then
\[
 \boxed{\ (gD/y-\Lambda-U)^2\ \le\
 (1/y-b^2-db^2g)\,[T-g(D-\Lambda)+(2y-g)U].\ }                 \tag{X.1}
\]
Indeed take \(C=P^{-1/2}MP^{-1/2}\succeq gbI\) by similarity, and let \(Jv=\Pi P^{-1/2}v\) denote T215's isometry into square-integrable tangent fields. Let \(\mathcal B=P^{-1/2}\mathcal U P^{-1/2}\). Then \(J^*AJ=C,\ J^*A^2J=C^2+\mathcal B\); by nonnegative curvature,
\[
 (AJ-JC)^*A(AJ-JC)\succeq0
 \ \Longrightarrow\ 
 J^*A^3J\succeq C^3+C\mathcal B+\mathcal B C .
\]
Thus \(bT\ge\operatorname{tr}PC(C-aI)^2+2(gb-a)U\), using the **physical** lower bound \(\operatorname{tr}PC\mathcal B=\operatorname{tr}MP^{-1}\mathcal U\ge gbU\). The first three moments of \(C\) with weight \(P\) are \(d,(1-B)/a,1-B-\Lambda-U\) (starting with degree zero). In a C eigenbasis use Cauchy on \(C_i-a\) with nonnegative weights \(P_{ii}(C_i-gb)\). Their sum times b is \(1/y-b^2-db^2g\), their first moment of \(C_i-a\) is \(gD/y-\Lambda-U\), and their second is at most \(b[T-g(D-\Lambda)+(2y-g)U]\). This proves (X.1) without any joint diagonalization.

## 2. Enter the tangent metric

By T217 \(da^2<1.300\), so \(.143<a<.183,\ .53<y<.705,\ B<.0485,\ D<.349\). In this part \(c\) denotes a bound \(Z\preceq cM\), implying \(N\preceq cF\) when \(pc<1\); it is **not** the reference curvature. Use G254 §1's ordinary moment algebra (not its optional conditional mean theorem). It starts with \(X<.157,\ T<1.03,\ M\succeq.39bI,\ c=1.90\). To make the substitutions explicit put
\[
 C_0=1.915/4.224,\quad h=p(.732+1.1\cdot.075)/4.224,\quad
 j(\mu_+,Y)=\frac{h+p^2(.33)(6.4/1.6725-1)+B_+(1-C_0/2)
 +(h+p\mu_++C_0B_+)^2/[4C_0(1-B_+/2)]}{1-C_0},\quad B_+=p^2 Y.
\]
Then \(T\le.604D+j(\mu_+,Y)L\) if \(\mu\le\mu_+,\ y\le Y\). At \(w=1/(1-pc)\), \(L\le wT\). For \(T\le T_0,\ a\le A_0\) use R268 as in R299 §1:
\[
 J_+=\left[\sqrt{\frac2{1.6725}\{1.915+4.224h(w+\sqrt{w/.93})\}}+\sqrt{1/.93}\right]^2,\quad
 \mu_+=\frac{A_0+p(1+p\sqrt{wJ_+}/2)T_0/.951}
 {.975(1-p^2 wT_0/.951)} .
\]
Indeed \(1-B>.951>.975^2\); the normalized radial cost is at most \(T/.93\) by the first angular inequality in T215 §2 and the elementary \(2\sqrt{Lw_0}\le L+w_0\). The two formulas use the same angular comparison as a bound twice, not two separate subtractions.

Starting at \(T_0=1.03,c=1.90\), take \(A_0=.183,\ Y=.705\), and repeat six times:
\[
 j=j(\mu_+,Y),\quad T_0\leftarrow\frac{.604(.349)}{1-wj},
 \quad X_+=p^2(Y+wT_0),\quad m_0=1/(2+wX_+),\quad
 c\leftarrow A_0+\sqrt{T_0/m_0}.
\]
Here \(M\succeq m_0 b I\) and the last step uses T134's moment variance, exactly as G254. One gets \(c<1.07,\ T<.367,\ j<.307,\ X<.084,\ m_0>.47\).

Now (215.7) gives
\[
 \Lambda+\eta R\le b^2 wT,\qquad \eta=.945,                    \tag{X.2}
\]
since its R245 square completion needs only \(M\succeq.116 I,\ N\preceq1.50F\), and \((1-.0485)^2(1+.10 b_-)^2>.945\). Thus \(\Gamma<.04\). As \(F\prec .576 I\), (296.3) at \(\|N\|\ge.50\) would give \(\Gamma\ge b_-(.50-.183(.576))^2/.576>.069\). Consequently T215 §4 applies with \(X<.084\), and we can use
\[
                  g=.50565-.0172(y+L)\ge .484 .
\]
This is a floor for \(\operatorname{Sym}(MP^{-1})/b\); no lower bound for \(M/b\) stronger than .47 will be needed separately.

## 3. Four scalar implications independent of rank

Suppose \(g,c,j\) are valid, rounded respectively down, up, up. Set \(\ell=L/D\),
\[
 e=\frac{.604}{1/w-j},\quad t(l)=.604+jl,\quad
 u(l)=\frac{3p^2}{\eta}(w t(l)-l).
\]
Then \(0\le\ell\le e,\ T/D\le t(\ell),\ U/D\le u(\ell)\) by (X.2). For each line below \(0\le p^2\ell+u(\ell)<.185\) (check endpoints). Thus (X.1) implies
\[
 D [g/y-p^2\ell-u(\ell)]^2\le
 (1/y-b^2-db^2g)[t(\ell)-g+gp^2\ell+(2y-g)u(\ell)] .             \tag{X.3}
\]
The positive bracket on the left exceeds .50 by the actual endpoints \(g\ge.484,\ y\le.705\). The factor on the right is nonnegative by the weighted sum.

To refute \(D\ge K\), it suffices to disprove (X.3) at \(D=K,d=39,b=b_-\). Indeed \(y\) is the positive root \(b^2(dy^2+y)=1+D\). At fixed d,b the left increases with D: \(d\log y/dD=1/(2+2D-B)\), and \(p^2\ell+u\le.185<(g/y)(2-B)/(2+2D-B)\). At fixed D it increases with d,b. On any path lowering the parameters to these endpoints we retain \(y\le.706\), since \(D\le.349\) gives \(y\le.706\) even without the initial m cap (this .706 also suffices in both checks). The first factor on the right is
\[
 \frac{b^2+\sqrt{b^4+4db^2(1+D)}}{2(1+D)}-b^2-db^2g .
\]
It decreases in each of \(D,d,b^2\): regard \(db^2\) and \(b^2\) separately, using \(1/\sqrt{b^4+4db^2(1+D)}<g\). Further, the second factor has form \(r+s y\) with \(r\ge .604-g(1+.185)>0,\ s\ge0\); its product with the first is decreasing in D at fixed d,b since \((1/y-\text{constant})(r+sy)\) decreases with y. This proves the reduction (equivalently lower D first, then d and b).

At the lower endpoint let \(Y=y\). Test the difference left minus right as a quadratic on \(0\le\ell\le e\); the three controls are at \(0,e\) and the polarization at \(0,e\) (replace the square by the product and the affine term by its endpoint average). The following table lists strict lower bounds on those controls, and upper bounds \(G,v\) used afterwards.
\[
\begin{array}{c|ccc|ccc|cc}
 K&g&c&j&0&\mathrm{mixed}&e&G&v\\\hline
 .245&.484&1.07&.307&.0294&.0159&.0041&.027&.31\\
 .219&.487&.94&.301&.0267&.0142&.0033&.022&.29\\
 .198&.489&.78&.297&.0242&.0127&.0025&.018&.26\\
 .185&.490&.68&.295&.0219&.0106&.0005&.016&.25
\end{array}
\]
Here are the feedback details for passing from one row to the next. Having \(D<K\) gives \(T\le Kt(e),\ y\le Y,\ a\le b_-Y\) (a decreases with d,b). Bound \(\Gamma\le p^2wKt(e)/\eta<G\). Set
\[
 f=\tfrac12(\sqrt{4v(1-v)+p^2v^2}+pv),\quad
 E(v)=\frac{b_-(v-b_-Y f)^2}{f(1-.143 f)},\qquad
 c'=\max_{s=.47b_-, f}\left[\frac{s}{1-v+b_-s}+\frac Gs(2+w)\right] .
\]
Then \(E(v)>G\) implies \(\|N\|<v\) and \(Z\preceq c'M\) exactly as in R297 §2 with \(1/\sigma\le2\) (both f and \(v/f\) increase on \([v,.50]\), and \(v/f>b_-Y\)). The next \(g\) is bounded below by \(.50565-.0172(Y+Ke)\); the next j above by \(j(\mu_+,Y)\) from §2 with \(A_0=b_-Y,T_0=Kt(e)\) and the old w. The four successive \((E(v),c')\) have lower/upper bounds \((.02712,.921),(.02360,.766),(.01867,.674),(.01720,.647)\); \(g\) in the first three updates exceeds \(.48783,.48910,.49010\), and j is below \(.29789,.29557,.29378\). At the last line \(\mu<.248\), \(Y<.660061\); hence \(.2495-a>.2495-.2591(.660061)>.424(.185)\), proving the statement. S98zzzx.py merely reproduces these substitutions with rational square-root brackets. No ranks or contact configurations are enumerated.

