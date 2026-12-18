# S-OPTION-33. Match the two tests at their crossing, not by a grid

**Conditional lower side only.** Use the setting of S32, G312, V283 and V282 on a positive ordinary T133/T240 contact, including the odd nonnegativity in T258 (R359) and T272's reciprocal polar. Write \(g=.490,\ z=\sqrt D,\ R=r+\alpha=\gamma-g+1.51b^2 k\). In G305.2 with \(j=.31\), the following lower prices are admissible, **with unchanged right-hand side**:
\[
\begin{array}{c|l|l}
 &\text{conditions}&\text{price}\\ \hline
 I &D\le.12,\ R\le.10,\ \text{and }(D\ge.0676\ \text{or } R\ge.072)
    &9.30+19D-86R\\
 II&D\ge.12\ \text{or }R\ge.10&12+16D-97R.
\end{array}                                                     \tag{33.1}
\]
In particular this is the maximum of alternative dual tests where both lines apply, not the sum. The argument uses the projected test only below the crossing with the unprojected block return. In that region, the same displacement away from the crossing pays the loss in both the numerator and the reciprocal denominator.

### 1. Localized angular debit in I

In case I the \(T_W\) of G312 satisfies
\[
 T_W\le .218+.41D-1.20R.                                      \tag{33.2}
\]
Indeed \(y>.85\). Use the first line of (312.2), with the sharper T272 error \(z(.01788+.0461r+.00724D)\), and S32 row B. Drop the favorable D term in w. Increase the explicit \(b^2\) to \(1/16\) as the cost coefficient
\(g^2+.00183k+1.02\gamma-(1.02+.425)\lambda\) is positive. Decrease \(\gamma\) to \(g+R-.094375k\) with coefficient .93625. Thus, since \(z<.347\),
\[
 J\ge.4437+.795R-.089k+.090\lambda-.018z-.003D.
\]
Insert in G312 §3:
\[
 T_W\le y[1-2J-.99(.36-.16y)]+[1.02(1+D)-.0484y]\lambda
                  +.8(.0345+.075k).
\]
Substitute \(k\le.4831-1.077\lambda+.05z+.024D+.067R\) and then
\(\lambda\le.274+.27R+.015D+.016z\) from (312.3), both with positive coefficients. Use convexity at \(y=.85,1\) and affinity at \(R=0,.10\). The respective deficits from (33.2) have constant terms at least .01415, linear coefficients at least −.05647, quadratic coefficients at least .08323, and tail \(-.01632z^3-.0153z^4\). Hence every deficit exceeds \(.014-.057z+.075z^2>0\). In II we use \(T_W<.225\) from G312 as is.

### 2. The same signed price as V283

Write the desired line \(A-BR\), with \((A,B)=(9.30+19D,86),(12+16D,97)\), and \(D_0=.0676,.12\), respectively. The V283 singleton price \(6.39+2D-Mr\), \(M=\max(36-100D,34-50D)\), suffices when \(D\le.04\): here \(R\ge.072,.10\), respectively, so check both endpoints in D, replacing r by R. On \([.04,D_0]\) take the block price
\[
 1.20[6.39+2D-(34-50D)R]-.0275/D .
\]
After the same R substitution, the difference is concave in D with endpoint lower bounds \(.443,.385\) and \(.296,.146\), respectively. Thus assume \(D\ge D_0\). The block price again suffices unless
\[
 R\le S:=\frac{A-1.20(6.39+2D)+.0275/D}{B-1.20(34-50D)} .
\]
Put \(u=D-D_0\ge0,\ v=S-R\ge0\) (local variables, not the support or pressure variance). Directly,
\[
\begin{array}{c|cc}
 &\text{lower for }S&\text{upper for }S\\\hline
 I &.06417+.12u&.06418+.20u\\
 II&.09768+.08u&.09769+.11u .
\end{array}                                                        \tag{33.3}
\]
For example clear by \(D[B-1.20(34-50D)]\); the four margins have positive constant terms, and after discarding those and dividing by u their coefficients (constant first) are
\[
 (.055724288,6.35236,-7.2),\quad(.21118528,-2.0868,12),\quad
 (.091152,2.0912,-4.8),\quad(.137794,.0274,6.6).
\]
Use \(0\le u\le.12\). In particular \(A-BR\le L_0+9u+Bv\), with \(L_0=5.067,4.45\).

### 3. The angular plane grows from the same crossing

Apply V282. The actual inputs give \(e_b=b^2k\le.02875\) and
\[
 Y=y-g\ge Y_-:=.461-.827D,\qquad Y\le Y_+:=.51-.254D,\qquad
 h=.461+.07D\le Y+.899D .
\]
In V282 §3 we may use
\[
 r_0=\frac{.417D}{1-1.46D},\qquad
 r_1=\frac{R-r_0}{1+3.54D+6D^2}=:\frac{R-r_0}{a_0}.
\]
Indeed \(r_+\ge D[g-ye_b+y r_-/(y-g)]^2/[y-g(1+D)]\).
The constant dominates \(r_0\) by \(.46125^2/.51>.417\) and
\((g+.575(.44658))/.51>1.46\). The coefficient of \(D r_-\) dominates \(3.54+6D\): use
\[
 \frac{2(.46125)y}{Y[Y-gD]}
 \ge \frac{.9225(1-.254D)}{(.51-.254D)(.51-.744D)}\ge 3.54+6D
\]
by decreasing in y and multiplying out. Thus \(R\ge r\ge r_0,\ r_-\le r_1\). The weighted mean in V274a is at least \(.899D\). Hence V282's plane fraction may be taken as
\[
 U=\frac{.97125-r_0/h}{1.016}
       -\frac{(a_0-1)/h+1/(.264Y_-)}{1.016a_0}\,(R-r_0) .
\]
In fact this is the estimate before the numerator test with \(r_+\) replaced by \(R-r_-\) and \(r_-\) then increased to \(r_1\); \(1/(.264Y_-)>1/h\).

The last coefficient is at most 7.72. Indeed the polynomial
\[
 .264Y_-\{(7.72(1.016)h-1)a_0+1\}-h
\]
is concave on \([.0676,.24]\) (its coefficients of powers 2–4 are \(.00509\ldots,-3.45011\ldots,-.71923\ldots\)), with endpoint values exceeding .00061 and .00952. Therefore
\[
 U\ge .97125/1.016-7.72S+
       [7.72-1/(1.016h(D_0))]r_0+7.72v
    \ge U_0+1.30u+7.72v,\qquad U_0=.635,.540.
\]
For the second step insert the upper line of (33.3) and the ordinary tangent of the convex \(r_0(D)\) at \(D_0\); the intercept/slope pairs exceed \((.63583,1.3340),(.54294,2.5976)\).

### 4. Finish by the positive product

In the notation of (282.1), set
\[
 V=17.5[2.598U-.009Y_+-2.041T_W],\qquad H=2+16DU/Y_+^2.
\]
Then the available price is \(V H/(17.14+.827H)\). Substitution gives
\[
\begin{array}{c|cc}
 & V\ge & H\ge\\\hline
 I &22.76+44u+308v&4.827+34v\\
 II&16.43+44u+350v&6.50+64v .
\end{array}
\]
Indeed in I use \(T_W\le .218+.41D_0-1.2(.06417)+.41u+1.2v\), in II use .225. In particular V is positive, so V282 applies. For either pair of lower lines \(\underline V,\underline H\), and \(L=L_0+9u+Bv\), the expression
\[
 (\underline V-.827 L)\underline H-17.14L
\]
has positive constant and both linear coefficients (respectively \(>2.78,22.2,300\) and \(>6.60,83.36,906\)); all higher coefficients are nonnegative by inspection. This proves (33.1). Only scalar endpoint comparisons enter this last maximization.
