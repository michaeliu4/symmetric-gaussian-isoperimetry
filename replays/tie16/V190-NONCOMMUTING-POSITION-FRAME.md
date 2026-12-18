# V190. Noncommuting control of the position frame

Use the S98zzza notation, with \(M=E x\nu^\top/a,\ N=E \nu\nu^\top,\ \Sigma=Exx^\top=I-N+B\epsilon M,\ B=b/a,\epsilon=a^2,\ p=au,\ K=a^{-1}E[(\nu/p)x^\top]\Sigma^{-1}\).
Assume the following bounds (the intended application is \(n=18\), 16/17):
\[
\begin{split}
 &.055\le\epsilon\le .0602,\quad 1\le B\le1.081,\quad
 p\ge .26,\quad E(1/p-1)^2\le.0069,\quad E(p-1)^2\le.54\epsilon^2,\\
 &.493(I+2N)\preceq M\preceq1.911 I,\quad
 N\preceq\epsilon(.35 I+1.942 M)/.93,\qquad \Sigma\preceq1.017 I.
\end{split}
\]
For unit directions e assume \(E x_e^4\le3.08,\ E x_e^8\le112,\ E\nu_e^4/p^2\le 3N_{ee}^2\), from the coordinate recurrence and (zk.3). Then
\[
 \|K\|<2.49,\quad\|K-1.277 I\|<1.21,\quad
 \|K^{-1}\|<2.26,\quad\|K^{-1}-1.17 I\|\le1.17.
\]
In particular the tangential columns of \(K^\top\nu\) and \(K^{-1}\nu\) cost at most 1.21 and 1.17. No simultaneous eigenbasis is assumed.

### 1. Directional fluctuation and ordinary bounds

Write \(\Delta=K\Sigma-M,\ V=N_{ee}/\epsilon\le4.367\). Cauchy–Schwarz twice gives
\[
 \|e^\top\Delta\|
 \le\sqrt V\,\sqrt{.54}\, .0602
 \left[3\left(3.08+(1+1/.26)\sqrt{112\cdot.0069}\right)\right]^{1/4}
 <.096\sqrt V.
\]
Indeed the factors of \(E|\nu_e x_j|\,|p-1|/p\) use the fourth moments of \(\nu_e/\sqrt p,x_j/\sqrt p\) and \(E(p-1)^2\); for the position fourth moment use \(|p^{-2}-1|\le(1+1/.26)|p^{-1}-1|\). Since
\[
 \Sigma\succeq I-\epsilon[(.35 I+1.942M)/.93-M]\succ.852I,
\]
we have \(\|K\|<(1.911+.096\sqrt{4.367})/.852<2.49\). Also
\[
 \|M-1.277\Sigma\|
 \le\max\{1.911-1.277\cdot.852,\ 1.277-(1-1.277\cdot.0602\cdot1.081).493\}<.826.
\]
This gives \(\|K-1.277 I\|<1.21\). Finally
\[
 e^\top K\Sigma e\ \ge .493+.986\cdot.055 V-.096\sqrt V >.4505,
\]
so \(\|K^{-1}\|<1.017/.4505<2.26\).

### 2. A sharper inverse column by accretivity

Set \(T=\Sigma^{-1}-.983 I,\ t=e^\top T e,\ Q=M-.493I,\ v=e^\top Qe\). Then \(0\preceq T\preceq .191 I,\ 0\preceq Q\preceq 1.418 I,\ v\ge .986\cdot.055 V\).
By squaring \(\Sigma^{-1}=.983 I+T\) and using \(T^2\preceq .191T\), we get
\(\|\Sigma^{-1}e\|\le .983+1.10t\).
Thus
\[
\begin{split}
 e^\top Ke
 &\ge .983(.493+v)+.493t-\sqrt{.191\cdot1.418\,vt}
       -.096\sqrt V(.983+1.10t)\\
 &\ge .983\cdot.493+.983v+.272t-\sqrt{.191\cdot1.418\,vt}-.096\cdot.983\sqrt V\\
 &\ge .983\cdot.493+.734v-.096\cdot.983\sqrt V>.4285>1/2.34 .
\end{split}
\]
The two scalar completions use \(\sqrt V<2.09\) and the lower bound on v. Consequently for every h,
\[
 |h-1.17Kh|^2\le1.17^2|Kh|^2.
\]
Substitute \(h=K^{-1}e\) to finish. This is a conditional matrix lemma, not by itself an exclusion.
