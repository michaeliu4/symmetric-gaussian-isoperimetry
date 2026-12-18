# B173. A scalar-neutral positional variation

**Scope.** A new exact test identity for compact Gaussian stationary chambers with \(H-u=-b\). It can repair both currently known bad test jets locally without paying a scalar bill, but its cutoff derivatives have not been controlled on a whole chamber or a full spectral domain. This is not a pressure exclusion.

Use the notation of B172. Put \(e=(1-s^2)p-B=Dp\), \(D_0=d-uH=d-p(p-B)/a^2\), and let \(w=w(s,p)\) be smooth and vanish near \(e=0\). Set \(\lambda=wD_0/e\), extended by zero. Then the following is an integrated identity:
\[
\boxed{\quad E\big[w|X^\top|^2-\nabla w\cdot X^\top+\nabla\lambda\cdot\nabla p\big]=0 .\quad} \tag{B173.1}
\]
Indeed the first two terms have average \(E(w D_0)\) by the Gaussian divergence of \(X^\top\); the last has average \(-E(\lambda Dp)\). These scalar values cancel pointwise. Neither the dilation/support variance nor the angular prices or regression coefficient is spent. Smooth cutoffs depending on \(s,p\) are legitimate wherever these tests are defined and integrable. At a general point the coefficient-derivative term from \(w\) is
\[
\nabla w\cdot\big[(D_0/e)\nabla p-X^\top\big],
\]
which is not known to have the favorable sign.

Where \(w\) is constant, the extra derivative per unit w is
\[
|X^\top|^2 + \Lambda_s\,\nabla s\cdot\nabla p+\Lambda_p|\nabla p|^2,\qquad
\Lambda_s=\frac{2spD_0}{e^2},\quad
\Lambda_p=\frac{-(2p-B)e/a^2-D_0(1-s^2)}{e^2}.
\]
At the exact T175a and T180 normalized singleton jets, \(X^\top_i=(\partial_i p)/(ast)\), and the other tangent components are zero. The rational boxes from T175a/T176 and T180, respectively, give
\[
\begin{array}{c|ccccc}
 &e&D_0&\partial_i p&|X^\top_i|&(\Lambda_s,\Lambda_p)\text{ lower}\\\hline
{\rm T175a}&(.15296,.15299)&(13.90,13.92)&(1.23110,1.23113)&>54.2&(933,-423)\\
{\rm T180}&(-.06255,-.06252)&(7.45,7.47)&(.7119,.7120)&>8.95&(3770,1605)
\end{array}
\]
For example, at the first jet \(p\in(.89417,.89419)\) and \(a=.199\), \(B=.048755\); at the second \(p\in(.9761658,.9761687)\), \(a\in(.14079317891,.14079317892)\) and \(b\in[.22052,.22054]\). The checks use the largest denominator for positive terms and smallest for negative terms. Hence the extra derivative is larger than \(3445w\) and \(3577w\) at the first and second jets respectively. A common smooth w can have value .000015 on disjoint neighborhoods of these jets and zero near \(e=0\). This repairs the first local raw failure (old bound \(>-.04920\)), and separately offsets the second's skew failure throughout the tested taper slope interval \([.50,1.20]\) (old bound \(>-.00938\)). It does not give a uniform inequality. In particular the standalone added derivative has mean zero on any genuine chamber, so a proof using it must have enough original-field slack where the added variation is negative. It is useful precisely as a way to redistribute derivative strength without an additional scalar cost, not as a new globally positive reserve.

A nonsingular parametrization is \(w=e^2\chi,\ \lambda=eD_0\chi\); use a smooth \(\chi\) supported in the problematic sectors, choosing it to make \(w\) flat there when testing these samplers. An actual global choice still needs a compatible radial/mixed-support analysis and an independent differential audit.
