# R197. Intermediate real-angle slopes at b≤.15

In R193 notation and under its parameter assumptions, the real-angle estimate
\(4(Y_x-Y_\alpha)\ge w{\cal B}_\theta(s) G\) holds at every s with the first three columns below for \(x\le X\). This is an alternative to R194 for the indicated sectors, not a discrete interpolation.
\[
\begin{array}{c|rr|rrrrrrr}
 X &w&\theta&Z&k&R&c&o&d&t\\\hline
 .20&.685&.86&2.38&1.47&.585&2.13&.40&.204&.242\\
 .22&.655&.84&2.20&1.41&.604&2.06&.37&.205&.244\\
 .24&.605&.90&2.10&1.41&.622&2.00&.33&.210&.249\\
 .27&.545&.89&2.00&1.41&.647&1.93&.24&.219&.259
\end{array}
\]

In R193 §1 use limits \(z\le Z,\ r\le X^{1/3}\le R,\ \omega=1-o{\bf1}_{z\le1.65}\). The clipping term is \(-C_k(z-c)_+\) with \(C_k\) using R in place of .534, since \(c\le 1.25/R,\ 2.4 RZ<4\). Use the same \(h_0=.15\), the listed slope k, and substitute d,t for .20,.237 in \(L_4\). These obey \(d\ge1/6+(XZ)^2/[8(1-(XZ)^2)]\) and \(t\ge1/5+(XZ)^2/[7(1-(XZ)^2)]\), while \(kXZ<.762,\ .15XZ^3<.41\). The indicated o is justified by \(V\le X(R-X)\) and
\[
 o\le.5-\frac{X(R-X)(1.65)^4}{48(1-1.32X)^2(1-1.32R)} .
\]
Direct substitution in the six columns of R193 §1 gives the following lower bounds, with the \(i=2\) row here divided by 2, so it bounds \(c_1\) directly:
\[
\begin{array}{cc|rrrrrr}
 X&i&1&2&3&4&5&6\\\hline
 .20&0&.94597&-.04054&.06709&-.00143&-.02461&.00965\\
 &2&1.08380&-.04925&.09223&-.04211&-.04404&-.08845\\
 .22&0&.90675&-.04040&.06521&.01379&-.02831&.00741\\
 &2&.98158&-.04643&.08388&-.01341&-.04591&-.06815\\
 .24&0&.87540&-.04247&.06736&.02359&-.03545&.00985\\
 &2&.90925&-.04697&.08280&.00066&-.05389&-.05715\\
 .27&0&.83600&-.04544&.07051&.03782&-.04929&.00193\\
 &2&.82658&-.04792&.08209&.01759&-.06976&-.06105
\end{array}
\]
The R193 moment series through orders 64 and 65 suffices. For \(u\ge1\) rescale as there: \(L_1\) contributes nonnegatively since the two endpoint coefficients after division by \(\sqrt\tau\) exceed .619, \(L_2\)'s cubic in \(\tau\) is concave (its quadratic coefficient plus three times its cubic coefficient is below \(-2\)), and \(L_4\) decreases (the derivative divided by \(\tau\) through degree two is convex and below \(-10\) at both endpoints, remaining terms negative). Scale the clipping hinge by \(\tau\), and retain the unscaled \(\omega\), for the lower bound on Q. Therefore for \(u\ge1\) the first moment row i=0 gives at least column 1 plus the negative parts (nonpositive contributions) of columns 4–6. For \(.65\le u\le1\) the same rule applies in both moment rows: the sum of columns 2 and 3 with weight u on column 3 is positive. For \(0\le u<.65\) add column 2 again as a negative cost in both rows.

For clarity, the resulting \(m,c_1\) lower bounds before and after that cost can be taken as
\[
(.9199,.9091),(.8784,.8541),(.8399,.7982),(.7867,.6957);
\qquad
(.8793,.8599),(.8379,.8076),(.7974,.7512),(.7412,.6478)
\]
respectively. For \(u\le1\) use \(m+v(c_1-\theta m)\) as in R193, and \(v\ge.5775\) if \(u<.65\); for \(u\ge1\) just use the first m bound. Multiplication by .75 proves the claims. The separate scalar checks only reproduce the displayed short moment sums.