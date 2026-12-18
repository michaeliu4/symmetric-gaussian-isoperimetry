<!-- Independently cold-checked within the stated scalar sector only; see V105 for integration. -->

# V103. Exact central comparison for the V102 blended trial

This is one part of the **scalar** condition in V102 (102.3), with a sharpened bound on \(Ef\). It treats **all** \(x\le.38,\ 0<s\le1.70\), and all normalized supports z. It does not assert the spatial inequality or the other chambers.

## A. Sharpened mean

In (102.2) and in the positive part of (102.3) one can replace .514 by .510. In the notation of V102 §2, the improved majorant is
\[
 f-.49-.22 y\le .35(y-.015)_++[.003s+.96(.93s-1+.065^2-w)]_+
 \le .0036+.21 y-.173 w+2.35 y^2(s+1)+3.7 w^2-1.85w(q-1).
\]
Indeed \(f_H-f_L\le.45s\), and for z below .93 one has \(.45(1-r)\le .003+.96(.93-z)\) by taking the tangent of the defining quadratic (the intercept error is \(.45(1-.96\cdot.865/.9)^2=.0026912\)). For the second inequality take the four affine choices and use the V102 §2 test, now with \(w_0=(.173+1.85(q-1)-.96j)/7.40\). Add 1.08 to the indicated cuts. The minima up to 5 exceed .000102, and those on the ray exceed .0245. Hence \(Ef\le.4936+2.35\cdot.006803<.510\).

## B. Paying the displacement

It suffices to treat \(z\le.93\). Write \(j=1-r\), where r is V102's blending parameter, and put
\[
 H=h_L,\quad F=f_L,\quad J=h_H-H,\quad N=f_H-F,\quad p_0=sP_0
\]
with \(p_0\) from V101 including .0065 on the right. The symbols J,N are local here and not the hinge and table quantities of V102. Define
\[
 U=F-.510(.93s+.004225),\qquad V=N+.2205s.
\]
Then \(f-.510p\ge U+jV\) since \(.93-z\ge .4325j\). Conversely \(z(.93-z)\le.93\cdot.4325j\) since \(z/(1+\sqrt r)\) increases. Thus \(2.4b(.93-z)(zx-a)\le .024j\) at \(x\le .38\). In this sector the second clipping term in (102.3) vanishes, and the angular potential is exactly G142's. It suffices to show the change of the value terms, *including* the new positive part but starting from the G142 comparison without a support rebate, is nonnegative.

Take
\[
 A=2(s^2-1)FN-T-.024s^3+4UV,\qquad
 B_1=(s^2-1)N^2-1.0472 J^2[(s^2-1)_++ .025s]+2V^2.
\]
Up to \(s=1\), put
\[
 T=(s^2-1)[2H(J_+-1.0472J_-)+.5209s^2-p_0]
       +.025s[2.0944H J_+ +.5354s^2-p_0].
\]
Here \(J_-,J_+\) are nonnegative. Above 1 set
\[
 T=(s^2-1+.025s)(2.0944H J+.5239s^2+.0115-p_0).
\]
The change is bounded below by \(2U^2+jA+j^2 B_1\). Indeed \(T\) is an upper bound for
\(\delta[2H J/d(sx)+s(P_H-P_L)]\), since \(0\le bx\le.0247,\ 1/d(sx)\le1.0472,\ -.0115\le D\le.003\), \(P_H=.5239s\), and \(J\ge0\) on the right. The term \(2B f_* j N\) is nonnegative and has been dropped.

For a short exact sign test take
\[
 R=0\ (s\le.75),\qquad R=1\ (.75<s\le1),\qquad R=2.6+1.7(s-1)\ (s>1).
\]
Then \(U>0,\ 8 B_1-R^2\ge0,\ A+RU\ge0\); this suffices since \(2U^2+jA+j^2B_1\ge2(U-jR/4)^2\). Here are coefficient checks by the binomial convention of V100. On the left use degrees \(1,5,6\) in s, split at \(22/47,.75\) (the first split is the sign change of J); minima in the three columns are bounded below by
\[
 (.148,0,0),\quad (.077,1.29,.129),\quad (.013,2.64,.011).
\]
On the right multiply each polynomial by \(t^{30}\) with \(s=t^{20}\), and use degrees \(50,110,110\). For the delay branch use the interval \(1\le t\le1.0008\); the lower bounds are \((.0096,.429,.00489)\). Beyond the delay use \(1.00074\le t\le1.027\), cut at \(1.005,1.015,1.022\), giving lower bounds \((.0099,.572,.00671)\) on all pieces. These intervals cover both branches since the switch occurs at \(\sqrt{1.0015}\) and \(1.027^{20}>1.70\). This proves the scalar comparison on the stated sector, retaining the hypothesis of G142's verified local scalar estimates but **not** requiring a global cap.
