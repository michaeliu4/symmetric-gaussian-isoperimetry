# V195. Changing the Young split at the shoulder (n=20)

Use S98zzzb §§1–2, V193 notation and unchanged \((\alpha,\beta,\sigma,\rho)=(.85,.17,.88,.17)\), with \(\eta=\min(L_+^5,L_+)\) and \(.024L^2\) centering charge. Assume \(E|\nabla H_0|^2\ge1.51E|H_0|^2\), the four V194 frame bounds and
\[
 .04965\le\epsilon\le.0577,\quad \epsilon S\le.156,\quad
 .25083\le b\le.25342,\quad 1.043\le B\le1.138,\quad p\ge.28.
\]
This establishes the S98zzzb completed sign on
\[
 \{L\le1,\ p\le.82\}\ \cup\
 \{L\le-.28,\ p\le.91\}\ \cup\
 \{.38\le L\le1,\ p\le1.015\}\ \cup\
 \{.5\le L\le1\}.
\]
No result in the other regions is claimed here. As before, none of the pointwise Young coefficients alters a global field.

### 1. Moving the cost from the derivative to the mass

In S98zzzb's completion there is room to lower the derivative price of the frame transport on the shoulder, precisely because \(b^2= B^2\epsilon\) is nearly fixed: using a smaller local Young multiplier \(j_0\) here improves R at the expense of the coefficient of \(|H_0|^2\). Keep \(1-\rho=.83\) fixed in the spectral step, as in S98zzzb. Since \(p^2+D\le1.156+L\), \(r=1+BL/4\),
\[
 p^4D/r^6\le(4/27)[(1.156+L)/r^2]^3
 \le (4/27)[2.156/1.25^2]^3<.39.
\]
Indeed use \(1+L/4\) as a lower denominator on \(L\ge0\) and \(1+1.138L/4\) on \(L\le0\); both ratio bounds increase up to the corresponding right endpoints. The global domain here lies in \(-1.08\le L\le1,\ .28\le p\le1.469\).

For boxes \([l,u]\times[i,j]\times[m,M]\) in \(L,p,B\), use V193 §1 with \((.05892,.122,18)\) replaced by \((.0577,.156,19)\), since \(\epsilon S=(19+B)b^2/B^2-1\). With its notation take, before expanding the squared costs,
\[
 c=\frac{M^2(1-U)^2}{4\max\{.17-.39j_0,\ .17-j_0j^4D_+/r_-^6\}},\qquad
 d=\frac{.01606}{.2533+.04965/j-.01606/j_0}.
\]
These are positive upper replacements for the exact c,d since \(.25342^2/4<.01606,\ B>1\). Apply V193 §2 unchanged except for centering \(.024L^2\) and replacing the norm and column costs by V194: \(2.74,2.33,1.401,1.29\), including \(2(1.401)\) as first coefficient in P.

### 2. Rational sign details

The ratio cuts are \(1.043,1.050,1.057,1.074,1.096,1.138\). Within each band these are the rows:
\[
\begin{array}{rrrr|rrr}
 l&u&i&j&U&V&j_0\\\hline
-1.08&1&.28&.74&1&0&.25\\
-1.08&1&.74&.82&.62&0&.25\\
-1.08&-.28&.82&.865&.15&0&.25\\
-1.08&-.28&.865&.91&.024&0&.25\\
.38&1&.82&.978&.56&0&.25\\
.38&1&.978&1.015&.25&0&.15\\
.5&1&1.015&1.038&.16&0&.14\\
.5&1&1.038&1.065&0&0&.15\\
.5&.83&1.065&1.152&0&0&.185\\
.83&1&1.065&1.152&.32&.05&.2\\
.5&.82&1.152&1.19&.02&.073&.224\\
.5&.82&1.19&1.228&.17&.173&.215\\
.82&1&1.152&1.228&.4&.11&.22\\
.5&1&1.228&1.265&.275&.265&.22\\
.5&1&1.265&1.323&.43&.36&.25\\
.5&1&1.323&1.469&.6&.56&.25
\end{array}
\]
Use the V193 §3 signed interval protocol, including the clipped quadratic lower bound for Q and the \(10^{-12}\) upward grid for \(\sqrt D\). At \(L=1\) the left derivative of \(\eta\) is the worse one and is used here.

The exact rational sidecar V195.py gives 16981 leaves including empty ones, depth at most 15; across all 80 rows A exceeds .004526 and the determinant exceeds .00010530. See V195.out. This completes the stated local sign only.

