# S-OPTION-10. The normal regression lower price also buys exterior displacement

**Scope.** At an actual positive T133 maximizing contact with \(0<b\le.10\), using the entering hypotheses of T252 (in particular V96 and only (107.2) of V107), we have
\[
 \boxed{\quad D<.255,\quad t=T/D<.614,\quad
 \gamma<.656,\quad\lambda<.414,\quad c<2.65\,b^2D.\quad}
\]
No exclusion is asserted. This is an extension of the initial fit step, not the last contraction or the terminal weak-axis sign. All pressure notation is T245/R247-finite-entry: \(a=1/Eu,\ y=a/b,\ B=ab,\ D=da^2-1+B,\ \epsilon=b^2D,\ M=EA,\ F=M+bN,\ Z=EA^2,\ \Sigma=I-N+bF,\ C_0=N-F\Sigma^{-1}F,\ c=\operatorname{tr} C_0,\ e=c/D,\ \gamma=\Gamma/\epsilon,\ \lambda=\Lambda/\epsilon\). In particular \(0<D<1,\ 1/2\le y<1,\ a<x_*<b\) by T252. As in S-OPTION-08, G170 is not used.

## 1. The same fit with two different weights

Set \(J=NF^{-1},\ G=J-aI,\ \mathcal R=Z-JM\succeq0,\ R=\operatorname{tr}\mathcal R\). Assume at some step \(N\preceq wF,\ Z\preceq w' M\). The normal price
\[
 \mathcal P=\operatorname{tr}GMG^\top+2G:\mathcal R
 \ge(1-bw)\Gamma/b+2G:\mathcal R
\]
is the linear test of \(Z-aM\) by G: \(Z-aM=GM+\mathcal R\). Hence
\[
 bT\ge \operatorname{tr}(Z-aM)M^{-1}(Z-aM)
 \ge\mathcal P,\qquad
 W(1.11)\ge\frac{\mathcal P}{1+1.11w'}.
\]
Both follow from the **lower** Schur estimate of T134.2, at zero and at 1.11, using \(M+1.11 Z\preceq(1+1.11w')M\). Thus if \(\mathcal P\ge r\Gamma/b\) then
\[
 t\ge r\gamma,\qquad 1-y>\ell\gamma D,\qquad
 \ell\le\frac{r}{(1+.1/.586)(1+1.11w')}.
 \tag{1}
\]
Indeed T135 (135.2) gives \((b+\omega)(x_*-a)>\omega W(1.11)\), \(\omega>.586\), and \(x_*<b\). This is not an addition of budgets: two separate necessary inequalities follow from the same nonnegative square.

Here are convenient operator bounds. V96 and the T252 preliminaries give \(1-Q\le1.422b^2,\ m=Es>.981,\ F\succeq .495 b I,\ M\succeq .48 b I,\ Z\preceq .759 M,\ \|Z\|\le.153\). For the M floor use \(F\succeq b(I+2N)/(3-Q),\,N\preceq I\). As in R247, \(N\preceq.759 F\) and \(\|N\|<.166\). Thus
\[
 .9975I\preceq\Sigma^{-1}\preceq1.20I,\quad
 \|F\|\le .759/.9975<.761,\quad \|C_0\|\le .759^2/(4\cdot .9975)<.145,
\]
using \(F\Sigma^{-1}F\preceq N\). For positive contractions X,Y,
\(\operatorname{Sym}(XY)\succeq-I/8\) by completing the square in \(X+Y\).
Apply this first to \(F(\Sigma^{-1}-.9975I)\) and then to \(C_0F^{-1}\), in \(J=F\Sigma^{-1}+C_0F^{-1}\). As \(R\le\Gamma\), we may therefore use
\[
 r\le1-.1 w-.0142-.507\min(.145,c).
 \tag{2}
\]
Indeed \(2(1-.9975\cdot.495)b^2+2b(.761)(1.20-.9975)/8<.0142\), and \(1/(4\cdot.495)<.507\).

## 2. Displacement and size feed back into the pencil

Let \(U=\Sigma^{-1/2}F\Sigma^{-1/2},\ I(f)=\operatorname{tr}\Sigma f(U)\) with scalar argument u. V232 and R247 §1 give \(U\succeq gb I\) for \(g=.496\), improving to .498 once \(D\le.41,\lambda\le.563\): test \(1-(2+(2+D\lambda)b^2)g+3b^2g^2>0\) using \(D\lambda\le.922\) initially. Keep y in (247.3):
\[
 \gamma\ge g-(2y-g)e+\delta,\qquad
 \delta=\frac{I((u-gb)(u-a)^2)}{bD}
 \ge \frac{(g-ye)^2 D}{y-g(1+D)}.                              \tag{3}
\]
For the first bound retain \(2(gb-a)c\) in the mixed trace in T245 (245.8); the second is weighted Cauchy since \(I((u-gb)(u-a))=(g/y-e)D\). It is used only with \(e<g\), so the denominator is positive.

With current bounds \(D_0,e_0,\gamma_0\) on \(D,e,\gamma\) one may improve the two operator ceilings:
\[
 \begin{split}
 \rho &= .1+[.120\,D_0(\gamma_0-g+(2-g)e_0)]^{1/3},\\
 w&=\min\{.759,\rho+e_0 D_0/.0495\},\\
 w'&=\min\{.759,w+.1 D_0\gamma_0/.48\}.
 \end{split}                                                   \tag{4}
\]
Here ceilings may always be rounded upwards. The largest-eigenvalue summand gives \((\|U\|-a)_+^3\le1.20\delta bD\). Next \(F\Sigma^{-1}F\preceq\rho F\) and \(\|C_0\|\le c\); in (4) the updated e bound is always of the form \(c\le(e_0/.01)b^2 D\), so \(c/(.495 b)\le e_0 D_0/.0495\). Finally \(Z=JM+\mathcal R\preceq w M+RI\) since \(JM\preceq w M\) by conjugation in the \(F^{-1/2}NF^{-1/2}\) basis. This proves (4).

## 3. Four contractions

In (1) the output coefficients \(r,\ell\) in each row are lower bounds rounded down, computed by (2) and (4). The input columns are the preceding outputs; start at \(t_0=.844,\ D_0=1\). In the first two rows use \(w=w'=.759\), in the last two use (4).
\[
\begin{array}{c|cccc|cccc|c}
 D_0&w&w'&r&\ell&\gamma_+&t_+&\lambda_+&e_+&D_+\\\hline
 1&.759&.759&.836&.387&.871&.728&.563&.058&.410\\
 .410&.759&.759&.897&.415&.722&.647&.455&.033&.320\\
 .320&.533&.582&.926&.480&.672&.622&.425&.028&.272\\
 .272&.446&.485&.936&.516&.656&.614&.414&.0265&.255
\end{array}
\]
Here \(e_+\) denotes the stronger assertion \(c/\epsilon\le e_+/.01\).

* For the first three outputs take \(C=.109\) on the first row and .088 thereafter, \(A=(1+C\sqrt{t_0}+C^2 t_0/8)^2/2\). T252 implies
\[
 \gamma\le A/r^2,\quad t\le A/r,\qquad
 \lambda\le(8/27)/(r-C)^2 .
\]
For the last one use its penultimate inequality \(t\le\sqrt{2\lambda(\gamma-\lambda)/\gamma}+C\sqrt{\lambda t}\) with \(z=\lambda/\gamma\in[0,1]\) and \(s=t/\gamma\ge r\), so \(\lambda\le 2z^2(1-z)/(s-C\sqrt{zs})^2\); \(s-C\sqrt{s}\) increases there and \(r\le1\). The case \(\gamma=0\) was already excluded by \(t>0\) and T252.

* For the e output use the normal fit R246-affine-center §§1–2, **only the derivation**, with the separate Gauss price S-OPTION-08. Write \(h=\lambda_++\sqrt{\lambda_+ t_+/.99},\ S=\lambda_++t_+/.99,\ L=t_++ .01\lambda_++ .1\sqrt{h(2.5j+h)}\). At \(j=E(\theta-a)^2/\epsilon,\ Y=\operatorname{Var}(A+\theta\nu\nu^\top)/\epsilon,\ \theta=\operatorname{tr}A^3/q\), the bounds are
\[
 \begin{split}
 \sqrt j&\le\sqrt{(4t_+/3+.1h)/1.875}+.1\sqrt S/.981+\sqrt{D_0}\,L/.981^3,\\
 1.99Y&\le3.574t_++ .1(1.60j+h)+.01L/.981^2+2\lambda_+
 +.4\sqrt{\lambda_+j/2}+4\sqrt{(1+.01j)D_0Y\lambda_+/2}.
 \end{split}
\]
Indeed \(1-B\ge.99\), while the variance and centered angular estimates of T248 use \(E K/\epsilon\le t\); the only changes in R246 are \(m\ge.981\) and \(b\le.1\). The j test then the Y test at
\[
 (4.30,4.96),\ (2.12,3.10),\ (1.81,2.76),\ (1.65,2.61)
\]
have left minus right respectively \(>.015,\ >.026\) throughout, and each right/left ratio decreases. As \(b\|F^{-1}+b(I-N)^{-1}\|<2.04\), (246.2) gives
\[
 \epsilon Y\ge c(1-2.04\min(.145,c))+R.
\]
Start at \(e_1=.01Y_+/.70\) and twice replace by
\[
 e_{i+1}=.01\frac{Y_+-\max(0,g-(2-g)e_i-\lambda_+)}{1-2.04D_0 e_i}.
\]
These give upper bounds \(e_3<.05626,.03186,.02781,.02604\), proving the listed outputs.

* For the D output, if \(D\ge D_+\), then by (1) \(y\le Y_0=1-\ell D_+\gamma\). In (3) replace D by \(D_+\), e by \(e_+\), and y by \(Y_0\) in the displayed elementary fraction and linear term; all changes decrease the lower bound. Thus with \(H=Y_0-g(1+D_+),\ A_0=\gamma-g+(2Y_0-g)e_+\) we need \(A_0 H\ge (g-Y_0 e_+)^2D_+\). But \(A_0 H\) increases through \(\gamma_+\), as
\((1-2\ell D_+e_+)H-\ell D_+ A_0>.08\) at that endpoint and is decreasing. The right side increases too, so test the **difference**: its derivative is bounded below by \(.08-2\ell D_+^2 e_+g>0\). At \(\gamma_+\) the right side exceeds the left by \(>.00908,.00419,.00184,.00145\) respectively. This proves the D contraction, completing all four passes.
