# R233. Projected inverse-support angle credit through pressure .22

Under R179, take \(.20\le b\le.22\). In R216's notation let
\[
 .50\le x\le.68,\quad .10\le q=a/z\le.305,\quad da^2\le M,
 \quad 0\le\mu\le\min\{.430,z(zx-a)/(M-z^2)\}.
\]
If \(M=z^2\) take zero. Write \(u=1/s,\ V_0=\mu(x-q)\). Then \(V\ge V_0\) and
\[
 4s(Y_x-Y_\alpha)\ \ge K V_0.
\]
For \(1.05\le u\le1.30\) take \(K=.29+.70(1.30-u)\). For \(.40\le u\le1.05\), with \(A=x-.50,\ C=\mu-.35,\ G=q-.20,\ D=u-.65\), take
\[
 1000K=1562-2553A+599C+515G-2123D-1947AC-1243AG+6304AD
                  +1890CG+1232CD-666GD.
\]
Both apply at the join. In either expression \(\partial_\mu(\mu K)\) is positive, by the endpoint check of each variable for the displayed multiaffine expression.

The first inequality is Cauchy with \(H=1-q/T\) in R216 §1. The second repeats that two-coordinate projection, reciprocal quadrature and supporting-plane argument exactly. Change only the weight tilt error .00341 to .00413, valid by \(.0852b^2<.00413\) and R179. For the chord parameters use the full pressure interval with midpoint .21 and these breaks in thousandths:
~~~
u≤1.05
x    500 525 550 590 630 680
mu     0 120 180 240 290 335 370 400 430
q    100 150 185 220 255 305
u    400 500 560 620 680 740 800 860 950 1050

u≥1.05
x    500 560 620 680
mu     0 125 250 375 430
q    100 175 225 305
u    1050 1180 1300
~~~
The signed weight lower bound and its logarithmic concavity persist on this interval: \(C_e\le.68,\ C_e''\le.19,\ |C_e'|\ge.45\). The tangent verification is independent of angular multiplicity and uses no spectral discretization. The exact rational sign minima, rounded down in \(10^{-7}\) units in x order, are
~~~
u≤1.05    12413 141615 12533 145300 12536
u≥1.05    1099062 1034835 860187
~~~
As in R216, this is a supplement to a **real-angle** comparison only; no credit on top of a nodal interpolation is inferred.