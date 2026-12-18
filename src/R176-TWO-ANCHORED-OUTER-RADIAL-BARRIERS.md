# R176. Two anchored radial comparisons for the outer half-angle bin

This establishes **(143.1)** of G143, using its scope and constants. It is a scalar comparison at real angles, not the assertion of the aperture. In particular \(0<b\le.065,\ .38\le x\le.50\), \(|\gamma/b-1|\le.004,\ C\ge.56\), and the secant and rank inputs are T131, T139 and B061 at a hypothetical positive maximizing hazard knot. We use V100's \(h,f,D_\pm,p_0,\mathcal D,B\) with the V101 change .023 to .0065 on the right.

Write \(F(s)=4(1-Y_x(s))\), where \(Y_x\) is R168's tilted tube with real angular parameter x and exponent \(1/x^2\). The key is **not** to approximate the slope at every radius. Use the pressure sphere once for an anchor at \(s=1\), then use separate differential lower solutions. They need not agree with each other at the anchor.

## 1. Anchor values

We claim
\[
 F(0)>-1.678,\qquad F(1)\ge .295(x-b)^2+.93bx,\qquad F(\infty)=4.
\]
The endpoints at zero and infinity use G143's final scalar estimate and dominated convergence. For the middle anchor write \(S^2+bxS=1,\ S>0,\ Z=Y_x(S),\ d_x=F'(S)/(2S+bx)\). As in G142 §3, now up to x=.50, we have
\[
 1-x^2/12\le Z,\qquad 4(1-Z)\ge .295(x-b)^2.                       \tag{176.1}
\]
Indeed the T131 real tangent dimension \(1/x^2\) is at least 4. Its total integral and exterior integral are both concave in the curvature \(\xi=xS\) all the way from the two active nodes to this value, and the exterior integral is increasing. The active larger curvature is less than b by T139. For the lower bound on Z take the ratio to that endpoint and use \(J\ge-x^2/12\) for the log density correction and increasing L in T131. For the upper, the exact computation of G142 §3 gives
\[
 4(1-Z)\ge4\cdot.527\cdot1.772
 \left[x^2/12-7x^6/360-x^4/288-.000013-.0837b^2-.17b(x-b)\right].
\]
Here \(\Delta L\le .5\,b^3/[12(1-.5b)]<.000013\); no other endpoint bound needs changing. After subtracting \(.295(x-b)^2\), the degree \((2,6)\) Bernstein coefficients in \(b,x\) exceed .000728.

For the slope the R161 expansion in R168 §1 gives \(d_x>.97\). In detail \(1\le u=1/S\le1.017,\ \tau\le.51\), the recurrence \(\mu_j\ge1+x^2/4\) holds at every real \(j=1/x^2\), \(D_1\le .54(x+b)\) in R168's convention, and \(\tau-T_0-x^2 T_1\ge-.025x^4\tau\). Thus
\[
 d_x\ge(1-x^2/12)(1-.0003x^2)
    -.065(x^2/12+.004)\cdot.54(x+.065)-.0035x^3>.97 .
\]
The derivative has a useful monotonicity: after the substitution \(y=st\),
\[
 s^2 F'(s)=4\int_{\mathbb R}(C+\tfrac\gamma2\operatorname{sgn}y)
 e^{-y^2/(2s^2)-by/s}\frac{y^2\psi(xy)^{1/x^2}}{1+xy}\,dy ,
\]
where the quotient vanishes at and below the cutoff. Its exponential factor has logarithmic derivative in \(\log s\) at least \(-b^2/4\). Integrate on \([S,1]\) to get
\[
 F(1)-F(S)\ge S^{b^2/4}S^2d_x(2S+bx)(1/S-1)
       = bx\, S^{b^2/4}S^2 d_x(2S+bx)/(1+S)>.93bx
\]
since \(S>.983\). This proves the anchors.

## 2. Two one-sided barriers

Define \(D=(1,x-.38,b)\) as a row only in this section and put
\[
 L(s)=D\begin{pmatrix}
 -1.685546&2.643832&1.226495&-4.52633&3.048143&-.683371\\
 0&.747311&-3.101514&6&-4.50697&1.021301\\
 .095119&1.035438&-3.174031&6&-6&2.279919
 \end{pmatrix}(1,s^2,s^3,s^4,s^5,s^6)^\top ,
\]
\[
 R(t)=D\begin{pmatrix}
 .012894&4.041715&1.62202&-2.093505\\
 .290699&-.117632&-2.521646&3.144798\\
 .532966&-.594489&-1.312654&.419858
 \end{pmatrix}(1,t,t^2,t^3)^\top .
\]
Then
\[
 F(s)\ge L(s)\quad(0\le s\le1),\qquad
 F(s)\ge R((s-1)/(s+1))\quad(s\ge1).                                 \tag{176.2}
\]
To see this, put \(p=1+s^2,\ R_*=b/p+2xs/p^2\). The R159 identity is
\[
 \mathcal L F=4(1+(b-\gamma)R_*),\quad
 \mathcal L f=-x^2(s^2 f'/p)'+[p/s+xb(s^2-1)/p]f'+(1+bR_*)f.
\]
Both barriers B satisfy \(\mathcal L B<4(1-.004 bR_*)\), as verified below. At a negative minimum of \(F-B\) the positive zeroth-order coefficient forces \(\mathcal L(F-B)<0\), impossible. The endpoint data are on the correct side: the differences between the three lower anchors and the four barrier endpoints \(L(0),L(1),R(0),R(1)\), in that order, have degree \((2,2)\) Bernstein minima above \(.00136,.01365,.00204,.321\). This proves (176.2) once the differential signs are checked.

For clarity the following are polynomial identities giving the differential signs. Multiply the residual \(4(1-.004 bR_*)-\mathcal L B\) by \(p^2\) on the left. On the right use \(v=1+t,\ y=1-t,\ s=v/y\), multiply by \(v(v^2+y^2)^2\), and use \(B_s=y^2R'/2,\ B_{ss}=y^4 R''/4-y^3 R'/2\). Each polynomial has degree at most \((3,3,10)\). Use the binomial rule of V100 §3 with degrees \((4,4,15)\) over the single \(b,x\) rectangle above, on eighths in s on the left and halves in t on the right. Lower bounds on the coefficients are
\[
 (.000209,.001215,.000136,.001515,.002793,.001263,.003607,.001574);
 \qquad(.00720,.6857).
\]
Only multiplication and the monomial coefficients
\(\sum_{j\le\min(i,h)}\binom ij a^{i-j}(c-a)^j\binom hj/\binom Nj\)
for \(z^i\) at index h in degree N on \([a,c]\) are needed.

## 3. Final scalar sign in G143

With the notation of V100 §3 use its lower polynomials \(F_{\mathrm{trial}},\mathfrak d,\mathfrak a,w\), including the revised \(p_0\). To avoid confusion, \(F_{\mathrm{trial}}\) is there denoted F and bounds the centered test from below; it is **not** the pressure integral. Form
\[
 T=B_{\mathrm{barrier}}+F_{\mathrm{trial}}-\mathfrak d-\mathfrak a
    -(.10+\eta b s^3)(x-.066)^2-.0062(1+s)w-.02(s-1)_+^4 ,
\]
where \(B_{\mathrm{barrier}}\) is either expression in (176.2) on its own side, and \(\eta\) is exactly as in (143.1). This is a lower bound for the desired residual: the reciprocal clipping inequalities of V100 remain valid since \(u=bx\le.0325\), and all other replacements there use only the sign of \(s^2-1\), the frozen bounds \(D_\pm\), and the mass parameter \(b^2/2\le B\le b^2\). Use both endpoints of B by affinity.

On the left expand T in degree \((5,5,15)\) on the same \(b,x\) rectangle and quarters in s. On the right set \(z=s^{1/10}\) and expand \(z^{15}(s+1)^3 T\) in degrees \((4,4,85)\) in \(b,x,z\), switching to ordinary powers of \(z-1.07\) on the final ray. The coefficient lower bounds, minimized over both B endpoints, are
\[
\begin{array}{c|l}
 \text{radial cuts}&\text{lower bounds}\\\hline
 s:0,.25,.5,.75,1 & .01373,\ .001046,\ .00315,\ .001347\\
 z:1,1.0015,1.02,1.04,1.06,1.07,\infty&
 .02427,\ .02781,\ .08405,\ .08410,\ 2.2439,\ .12078
\end{array}
\]
Use the indicated price on the closure of each open interval. This proves (143.1). The two tables are finite binomial sign reductions; the separate exact-arithmetic script is an optional replay, not a numerical approximation of the tube. The result is confined to the stated angular range and pressure assumptions.
