# V196. Two centerings for the moving frame

Use V194's definitions and directional assumptions, now with the n=21 inputs
\[
\begin{gathered}
 .0472\le\epsilon\le .05636,\quad1.056\le B\le1.166,\quad .25083<b<.25342,\quad
 p\ge.304,\quad E(p-1)^2\le1.125\epsilon^2,\\
 w=p^{-1}-1,\qquad Ew^2\le .01075,\qquad E|\nabla w|^2\le.01075,\\
 .511(I+2N)\preceq M\preceq2.086 I,\quad N\preceq.233 I,\quad N\preceq .73aM,\quad\Sigma\preceq1.017 I.
\end{gathered}
\]
Then
\[
 \|K\|<2.70,\quad \|K-1.365 I\|<1.39,\quad
 \|K^{-1}\|<2.28,\quad \|K^{-1}-1.24I\|\le1.24 .
\]
In particular the latter two centered norms bound the respective projected columns. No contact exclusion is asserted by this lemma.

### 1. Center before applying Cauchy

For a unit position coordinate y repeat V194 §1. We have \(C=Ey^2w^2\le.01075+.254^2 C/4+2\sqrt{.01075 C}\), hence \(C<.0645\). Thus
\[
 Ey^4/p^2\le3.08+2\sqrt{112\cdot.01075}+
 (.0645)^{6/7}[2094546(1/.304-1)^2]^{1/7}<6.242 .
\]
For any unit e put \(x=\sqrt{N_{ee}/\epsilon}\le2.222\) and let \(G=K\Sigma,\ \Delta=G-M,\ q_0=1.125(.05636)^2\).
Writing y for the coordinate along a unit vector f,
\[
 |e^\top\Delta f|^2
 =\epsilon^{-1}|E(1-p)\nu_e y/p|^2
 \le q_0\{\epsilon^{-1}E\nu_e^2 y^2/p^2-|e^\top Gf|^2\}
 \le (.1244x)^2-q_0|e^\top Gf|^2 .
\]
The first step uses \(Ep=1\), the second uses \(E\nu_e^4/p^2\le3N_{ee}^2\).

Write \(s=.847\). As in V192, \(\Sigma\succeq I-(1-b/.73)N\succ sI\), \(\|M\Sigma^{-1}\|\le\sqrt{.233/(.0472s)}\).
If \(e^\top Kh=\|K\|\ge2.70\) for unit e,h, take \(f=\Sigma^{-1}h/|\Sigma^{-1}h|\); then \(e^\top Gf\ge2.70s\). This would give
\[
 \|K\|\le \sqrt{.233/(.0472s)}
 +\sqrt{(.1244\cdot2.222)^2-q_0(2.70s)^2}/s < 2.698 ,
\]
a contradiction. The centered estimate as in V194 is
\[
 \|K-1.365I\|\le
 \frac{\max\{2.086-1.365(.767+.0472\cdot1.056\cdot2.086),
  1.365-(1-.0602\cdot1.365).511\}+.1244\cdot2.222}{s}<1.39
\]
since \(ab\le .0602\).

### 2. Keep the directional mean in a matrix product

For \(m=e^\top Me\ge.511+.0482x^2\), V192's chord gives
\[
 \|\Sigma e\|\le[1+1.864(1-.0472x^2+.0602m)-.847\cdot1.017]/2<
 2.28(m-.1244x)\le2.28\|K\Sigma e\|.
\]
The difference has minimum above .00207 after substituting the lower bound on m and completing a square.

Set \(T=\Sigma^{-1}-.983I,\ t=e^\top T e,\ v=m-.511\). Then \(0\preceq T\preceq.198 I,\ \|\Sigma^{-1}e\|\le.983+1.11t\), and
\[
 e^\top MT e=mt+[(M-mI)e]^\top(T-tI)e\ge mt-\sqrt{1.575\,v\cdot.198t}
\]
by the two variance bounds from the spectral intervals. Consequently
\[
 e^\top K e\ge.983(m-.1244x)+(m-1.11\cdot.1244x)t-
 \sqrt{.198\cdot1.575\,vt}.
\]
The coefficient of t is at least .412. Completing in \(\sqrt t\) leaves a coefficient on v of at least \(.983-.198(1.575)/(4\cdot.412)>.793\). Now
\(e^\top K e\ge.983\cdot.511-(.983\cdot.1244)^2/(4\cdot.793\cdot.0482)>.4045>1/2.48\), yielding the last bound as in V190.