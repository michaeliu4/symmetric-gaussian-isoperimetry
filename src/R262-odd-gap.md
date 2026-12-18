# R262. A two-square certificate of odd coercivity through .22

Use the hypotheses and proof of G293 §§1–3, replacing the pressure range by
\(.18\le b\le.22\). On a smooth compact convex centrally symmetric stationary Gaussian boundary in \(\mathbb R^{d+1}\) with even stability, the odd Gaussian drift eigenvalues counted with multiplicity satisfy
\[
 \lambda_{d+2}^{\mathrm{odd}}>1+\sigma,\qquad
 (d\le65:\ \sigma=.40;\quad d\le95:\ .30;\quad d\le130:\ .23).
\]
This is a spectral estimate only. It costs no pressure-contact or inradius information; the application to \(\mathcal R\succeq\sigma C_0\) uses the separate T213 Schur argument. The dimensional upper bound below is denoted \(D\), not the shape defect. The proof uses three fixed parameter choices for the **same** inequality, not a rank subdivision or numerical eigenvalue approximation.

## Radius proof

Retain exactly G293's radius, \(T=y-\alpha |X|^2\), odd lift \(h\nabla f+\rho f\nu/4\) and spectral polynomial \(\mathcal F\), with \(b_0=.18,\ b_1=.22\). Take the following constants; decimals are rational.
\[
\begin{array}{c|rrrrrrr}
D&\sigma&r&H&\alpha&j&v&\rho\\\hline
65&.40&.939&.239&.0284&.029&.181&1.011\\
95&.30&.960&.196&.016&.0222&.166&1.0086\\
130&.23&.960&.166&.0091&.0175&.151&1.0068
\end{array}
\quad
\begin{array}{c|rrrrrr}
D&DB&C&\omega&N&S&P\\\hline
65&.01256&.025&2.017&.133&.152&.03175\\
95&.01046&.0164&1.82&.112&.126&.02570\\
130&.00837&.0116&1.647&.096&.106&.02055
\end{array}
\]
All structural inequalities hold, including \(0<r<1,\rho>1,(1-\alpha)(1+r)>1\). Put \(V=N^2,\ \lambda=1+\sigma\). Use \(V\) in both reciprocal and cubic estimates. Direct substitution gives the following strict lower bounds, ordered as above:
\[
\begin{array}{c|rrr}
-\mathcal F(\lambda)/\lambda &.000042&.000042&.000020\\
\min_{\mathbb R}[\mathcal F(\lambda)-\mathcal F(\theta)]/(\lambda-\theta)
&.00081&.00053&.00033\\
\text{constant face (a)}&.00044&.00031&.00025\\
\min\Psi\text{ at six corners}&.0038&.0067&.0251\\
\min_{\mathbb R}\Phi_{\rm lower}&.00035&.00021&.00017
\end{array}
\]
For ease of verification both minima are of quadratics \(A+Bt+Ct^2\): use \(A-B^2/(4C)\). The spectral quadratic has leading coefficient \((B/j+1/\omega)/4\); the other in \(t-V\) has leading coefficient \(B/(V^2 H^2)-\omega>8\) and linear coefficient \(1-\sigma-2\omega(V-C)-(\rho-1)b_1/(2N)-B/V^2\), with original G293 letters.

Only the zero-penalty part of the moving radius remains. Write G293 (b) times \(t\), after the two substitutions there at \(S\), as \(a_0+a_1t+a_2t^2-a_3t^3\):
\[
\begin{aligned}
a_0&=Bz,\qquad a_3=\omega+DZ_0/(A_1F^2),\\
a_1&=-\omega C^2-P+[A_0(k^2-b_1 kS)-Z_0 r b_0 S^3/F]/A_1,\\
a_2&=1-\sigma+2\omega C+
 [A_0((2b_1-b_0)b_0-b_1 k/S)-2Z_0r(k-3b_0 S/2)/F]/A_1.
\end{aligned}
\]
There is no need to optimize the cubic. The single square \((H^2-t)(t-V)^2\ge0\) gives a lower quadratic \(A+Bt+Ct^2\) with coefficients
\[
 (A,B,C)=(a_0,a_1,a_2)+a_3(-H^2V^2,V^2+2H^2V,-2V-H^2).
\]
Here \(B,C\) are local quadratic coefficients. The matrix of this quadratic is positive by a short coefficient check in \(k\in[0,1]\). Namely, put \(M=A_1 F^2\); let \([P]_i=\sum_{j=0}^i [k^j]P\binom ij/\binom6j\). Then \(M,MA,MB,MC\) are polynomials of degree at most six. In all seven coefficients \([M]_i>0\); for \((A_i,B_i,C_i)=([MA]_i,[MB]_i,[MC]_i)/[M]_i\), the following are lower bounds for \(10^6(A_i-B_i^2/(4C_i))\), in order \(0,\dots,6\), followed by a common lower bound for \(C_i\):
\[
\begin{array}{c|rrrrrrr|r}
65&214&185&67&16&20&44&65&.332\\
95&151&140&61&19&9&13&21&.460\\
130&98&87&40&13&4&4&7&.595
\end{array}
\]
These are just products and sums using \(F=1+r(1-k), Z_0=(1-k)(F+k),z=k^2+(1-\alpha)(1+r)Z_0,\ A_0=1+r-r^2 Z_0,\ A_1=DA_0+r^2 Z_0\). Summing the positive quadratics with weights \([M]_i\binom6i k^i(1-k)^{6-i}\) proves the assertion. This closes (293.1); the spectral contradiction in G293 §§1–2 applies without change.
