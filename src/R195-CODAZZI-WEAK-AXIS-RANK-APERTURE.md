# R195. Matching the Codazzi price to the weak-axis Jacobi tilt

**Scope.** Positive T133 contact on 16/17 under R192–193 and R185 Case II, with \(16\le d=n-1\le47\) from the high-pressure exclusions (not any local field). Use \(p=.254,\ .25<b<p,\ a=by=1/Eu,\ B=ab,\ L=\Lambda/b^2,\ X=B+\Lambda\). The necessary rank bounds are
\[
\begin{array}{c|rrrrrr}
y&\le .69&[.69,.71]&[.71,.73]&[.73,.79]&[.79,.805]&[.805,.84]\\\hline
da^2<&1.284&1.294&1.299&1.302&1.298&1.294 .
\end{array}
\]
Above .84 retain the old R184 bounds (at most 1.291). Thus \(da^2<1.302\) globally, with both T196 stress spectra (.679, 35 equal offslots, \(da^2>1.315\); .666, \(da^2>1.3027\)) outside the permitted support. This is not a derivative claim.

## 1. Data and tilt

Below .64 the corrected S80 comparison \(da^2\le2y\) suffices. On each of the rows below write \(y_-,y_+\) for the endpoints and put
\[
 B_-=(.25)^2y_-,\quad B_+=p^2y_+,\qquad
 L_m=.87\cdot.88(.318+B_+),\quad X_m=B_++p^2L_m,\quad
 g=(1+.213p^2)/(2+X_m).
\]
Indeed R192, R193 and R185 give \(L<.87T<.87\cdot.88(da^2-1+B)<L_m\). In particular \(X<X_m<.078\). The R164 calculation as in R185 §3 gives \(M=EA\succeq gbP,\ P=I-E\nu\nu^\top\), since \((1-X_m)/(2+X_m)^2>.213\) and \((1+.213b^2)/(2+(y_++L_m)b^2)\) decreases in b. Use the same R185 reference estimate
\[
 W(1)/b\le(1+b/\omega)E_0-b L/\omega-.90b E_0^2,\quad
 E_0=.98614-y,\quad .680<\omega<.735 .
\]
The enlarged interval \([.64,.655]\) changes nothing: \(a\ge.160>.143\) and \(E_0<.35\), so the same monotonicity and R185 §2 endpoints apply.

Keep the R180 test \(\mathcal G+UK\) and notation \(R,\ t_i,\ V_i,\ H,\ F,\ C',\ \mathcal B,\ C,\ V=E|\mathcal B-C|^2/b^2\) there. Denote by \(j_B,j\) the J energies of \(\mathcal B,\theta\) divided by \(b^2\), \(z=EG/b^2\) in R192, and reserve \(w\) for the exterior Hermite weight by writing \(r=J(s,s)/b^2\). Take
\[
 u=.34,\quad U_0=1+u,\quad i=.14,\quad \xi=.095,\quad v=.155,
 \qquad d_J=2-U_0 B_+.
\]
Young on the two Cauchy terms of (161.2) with \(u j_B+i j\), leaving the R180 tilt terms, gives
\[
 d_J V\le U_0(2z+T)+(U_0+i)j+
 [C_2+C_o/u+2p C_t+C_t^2/i-U_0 B_-]L+
 \frac{-4\sum K_i V_i-2\operatorname{tr}K(bP-2M)H+\mathcal Q(UK,UK)}{b^2}.
\]
Here \(j_B=2z+j+T+B(V-L-v_\theta)\), so the negative \(L\) charge survives. Complete the H square as in R180 against \(d_J\operatorname{tr}HPH\ge1.23|H|^2\).

## 2. Cancel both the T and z coefficients

Let \(c=2(1+\xi)/1.6825\). Define
\[
 \lambda=\frac{U_0+1.915c(U_0+i)}{1-1.915c\,p^2/(4v)},\quad
 J_0=U_0+i+\lambda p^2/(4v),\quad J_1=cJ_0,\qquad
 \alpha=\frac{\lambda}{4(3.2J_1-2U_0)}.
\]
Add \(\lambda\) times R192's inequality
\(T\le\alpha V_A+z/(4\alpha)+(v+B_+)L+p^2j/(4v)\).
Pay the resulting \(J_0j\) by R192 (192.2), i.e.
\[
 J_0j\le J_1(1.915k-3.2z+.222[L+\sqrt{Lr}])
       +J_0(1+1/\xi)(.38)^2r.
\]
This uses the R271 geometric identity, not a derivative field. By definition the mixed z terms cancel exactly, and \(1.915J_1=\lambda-U_0\). Substitute \(k\le T-(1-B/2)r+B\sqrt{Lr}-BL/2\); thus T cancels too. Completing in \(\sqrt r\), write
\[
 \begin{aligned}
 X_c&=(\lambda-U_0)(1-B_+/2)-J_0(1+1/\xi)(.38)^2>0,\\
 d_J P_L&=C_2+C_o/u+2p C_t+C_t^2/i-U_0 B_-+\lambda(v+B_+)
   -(\lambda-U_0)B_-/2+.222J_1
   +\frac{[(\lambda-U_0)B_++ .222J_1]^2}{4X_c}.
 \end{aligned}
\]
The conclusion of (180.1) is now
\[
 \sum (1+4K_i/d_J)V_i\le b^2[\lambda\alpha V_A/d_J+P_L L]+P_K/d_J .
\]

## 3. Signs

Exactly as in R185 §3 Case II use \(c_H=1.23,\ \sigma=.75,\ \sigma_2=.66\), replacing 1.33 by 1.318 throughout \(N,C_o\) and \(2.078\) by \(2+X_m\) in the \(r_0\) polynomial. The off-diagonal bounds remain valid since \(g>.488,\ t_0\le.87,\ d_J>1.9112\). Here are \(y_-,y_+,w,w',G_0,G'_0,t_0,\kappa,r_0,d_0\), with both affine functions starting at \(y_-\).

```
 [.64,.69,.768,-2.75,.39,5.5,.87,.15,.0028,1.284],
 [.69,.71,.65,-2.4,.595,5.37,.86,.16,.0029,1.294],
 [.71,.73,.606,-2.30,.689,4.38,.85,.162,.00265,1.299],
 [.73,.75,.559,-1.88,.772,4.15,.84,.175,.00285,1.302],
 [.75,.77,.522,-1.60,.848,4.04,.827,.184,.00310,1.302],
 [.77,.79,.490,-1.71,.938,4.20,.811,.182,.00286,1.302],
 [.79,.805,.462,-1.91,1.03,4.31,.80,.179,.00261,1.298],
 [.805,.84,.438,-2.10,1.114,5.15,.785,.174,.00260,1.294],
```

Take \(K_i=\kappa(t_0-t_i)_+/(t_0-g)\). The two R180 convex-chord inequalities hold with this \(d_J\); thus a violation \(da^2\ge d_0\) implies the final inequality of R185 §4 with \(\alpha\) there replaced by \(\lambda\alpha/d_J\) here and the new \(P_L,d_J\). Indeed \(G_0 b^2\lambda\alpha/d_J<1\) over each row. R195.py repeats R185's exact polynomial tests unchanged in method, checking the final strict reverse at \(\omega=.680,.735,\ L=0,L_m\), by affinity in those coordinates \(1/\omega,L\). The two chord minima, polynomial \(r_0\) margin and final margin exceed respectively .00106, .000676, .000131, .000389. All scalar signs are tensor Bernstein over b,y after clearing positive denominators or univariate in t, with positive-root upper enclosures. No sampling of frames or shapes.
