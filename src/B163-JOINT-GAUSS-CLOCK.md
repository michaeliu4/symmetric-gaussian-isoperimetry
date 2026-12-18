# B163. The simultaneous Gauss and clock-direction test forces paired moment restrictions

For actual positive T133 quarter-pressure maximizing contacts in B154/B157/B162, let \(r=\sqrt{1-k_{\rm der}/T}\), \(\gamma=EG/(b^2T)\). The same signed V117 projection used for the discounted angular price now supplies a **lower** Gauss cost and an **upper** radial fraction simultaneously. The following are necessary estimates only:
\[
\begin{array}{c|rrrrrrr}
 T\text{ at least}&.18&.21&.24&.27&.30&.33&.35\\\hline
 r<&.83&.80&.76&.71&.66&.60&.55\\
 \gamma>&.1789&.2142&.2517&.2917&.3347&.3813&.4147
\end{array}
\]

Indeed \(bT=E[\Gamma:Y]+a\Lambda+E[f(q-p_{\rm supp}+B)]\) and the positive Jacobi pairing give
\[
    1-B\ell\le \sqrt{v\gamma}+b\sqrt{\ell(j_0(r)-\sigma\gamma)},
\quad
    v=V_A/T<b_{\rm v}:=.378/T_-,\quad \sigma=8/3 .
\]
Here \(j_0(r)=2.148+.278667(.9241+.993r)-.642 r^2\) by B154/R247a, and \(\gamma\le .62(1-r^2)\). Put \(q_+=.246^2(.9241)\) and \(A_-=1-q_+\). Replacing the first factor by \(b_{\rm v}\) and the factors \(b^2\ell,B\ell\) by \(q_+\) gives the uniform necessary ellipse-like inequality
\[
    A_-\le \sqrt{b_{\rm v}\gamma}+\sqrt{q_+(j_0(r)-\sigma\gamma)} .
\]
For each proposed radial cutoff \(r_0\), \(j_0\) decreases for \(r\ge r_0\) and \(\gamma\le g_0=.62(1-r_0^2)\). At fixed \(j_0(r_0)\) the right side is concave in \(\gamma\) and increasing at \(g_0\): check \(b_{\rm v}(j_0(r_0)-\sigma g_0)>\sigma^2 q_+g_0\). Thus it is at most its value at \(g_0\), which is strictly smaller than \(A_-\) by squaring the two nonnegative terms with directed exact signs. For the lower Gauss inequality use \(j_0(r)<2.435334\) by a single completed square and iterate
\[
    \gamma\ge \frac{(A_--\sqrt{q_+(2.435334-\sigma g)})_+^2}{b_{\rm v}}
    \quad\text{whenever }\gamma\ge g .
\]
Four directed scalar steps from zero yield each displayed threshold. The check companion uses only rational squaring. This preserves both observables of a single curvature projection, not an independent worst-case pair.

For a candidate improvement of T170, let \(u_*\) vary below its exact-cancellation choice \(\sigma/(\phi\gamma_{\rm row})\). The two occurrences of the Gauss moment then leave normalized coefficient \(\phi\gamma_{\rm row}/2-\sigma/(2u_*)\le0\) after pairing. A proved lower \(\gamma\) may be retained against that signed coefficient; it is not an additional geometric reserve. The diagnostic selector based on this idea is unfinished and does not verify the high-\(T\), high-ratio region.
