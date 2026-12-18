# R188. A real-angle outer line for the large-radius tail (with Variations)

Under R179–181 at the maximizing T133 knot \(.065\le b\le.10\), uniformly for \(.10\le x\le.50,\ 1.70\le s\le2.50\),
\[
 4(1-Y_x(s))\ge 1.12+.085(x-.10)+.18(b-.065)
     +\min\{1.05(s-1.70),\ .315+.79(s-2)\}.
\]
Here \(Y_x\) is the tilted integral with the single real power, so the angular rebate can be applied separately. The barrier coefficients below are from Variations.

## 1. Anchor

Write \(F=4(1-Y_x)\), \(S=\sigma_x,\ S^2+bxS=1\). We have
\[
 F(1)\ \ge\ .26(x-.10)^2+.945bx.
\]
Indeed R181 gives \(F(S)\ge.26(x-.10)^2\) and \(d_x\ge1\) up to .38. The derivative bound of R176 §1 implies
\[
 F(1)-F(S)\ \ge\ bx\,S^{2+b^2/4}d_x\frac{2S+bx}{1+S}
               \ \ge\ .950 bx\,d_x
\]
since \(S>.975\) and \(2S+bx=S+1/S\).

Above .38 the stronger \(F(S)\ge.295(x-b)^2\) from R181 suffices with \(d_x>.97\), as \(.035(x-.10)^2>.024bx\). To verify this d bound, use R168 §1 at \(q=x^2,\ 1\le u=1/S\le1.026,\ \tau\le1,\ 0\le D_1\le1\) (from \(T_1(u)=-u(u+3)/(4(1+u)^3)\)). By the same real gamma recurrence and \(1-q/12\le Z\le1\),
\[
 d_x\ge (1-.25/12)(1-.00017)-.10(.25/12+.000852)
             -4.104\cdot .1001\cdot .025\cdot .125>.97.
\]

## 2. Right pressure comparison

Put \(t=(s-1)/(s+1)\) and
\[
 g(t)=(1,x-.35,b)
 \begin{pmatrix}
 .01809&4.02764&1.55865&-2.17413&.82572&-.32752\\
 .18983&-.00269&-2.01968&1.17428&3.85532&-3.44326\\
 .29849&-.31753&-.45843&-.09059&-.69233&1.26039
 \end{pmatrix}
 (1,t,t^2,t^3,t^4,t^5)^\top.
\]
At the left endpoint the difference between the anchor bound and \(g(0)\) has Bernstein coefficients at least .00011095 in degrees \((2,5)\) in \((b,x)\) on the four successive .10 intervals in x and the full b interval. Also \(4-g(1)\ge.01\). As in R184 and R176 §2 the ODE lower-barrier test is
\[
 4(1-.000852 b R_*)-\mathcal L g>0,\qquad
 R_*=\frac b{1+s^2}+\frac{2xs}{(1+s^2)^2},
\quad
 \mathcal L g=-x^2\left(\frac{s^2}{1+s^2}\partial_s g\right)'
   +\left[\frac{1+s^2}s+\frac{xb(s^2-1)}{1+s^2}\right]\partial_s g
   +(1+bR_*)g .
\]
Multiply by \((1+t)[(1+t)^2+(1-t)^2]^2\); the resulting degrees are \((3,3,12)\). In Bernstein degrees \((4,6,20)\) in \((b,x,t)\), on the same b and x intervals and two t halves, the minima exceed respectively
\[
 (.00138,.0550),\quad (.00376,.1022),\quad (.00401,.0768),\quad (.00385,.00770).
\]
Hence \(F\ge g\) on the whole right interval by the maximum principle. Finally subtract the claimed line from g and multiply by \(1-t\). On the full b and x intervals, Bernstein degrees \((1,1,6)\), the minimum coefficients exceed .00188 and .00437 on \([7/27,1/3]\) and \([1/3,3/7]\), respectively. These are direct binomial identities, with optional rational replay attached.
