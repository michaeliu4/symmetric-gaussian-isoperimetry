# G089. Rank 13 and the high-pressure part of rank 12 are excluded as \(\chi_4\) contacts

Source: Geometry G85. Use [G088](G088-CHI4-CONTACT-EXCLUSION-RANKS-FOURTEEN-AND-FIFTEEN.md), [G082 angular witness](G082-WEAK-ANGULAR-WITNESS-WITH-MEASURED-COVARIANCE.md), [R096](R096-CHI4-ANGULAR-COVARIANCE-PRICES.md), and [S095](S095-CHI4-SHORT-SUPPORT-BOUNDS.md). The coordinator checked the angular variance cancellation and reran the five exact rational pressure rows with the stated uniform Taylor reserve. [Replay](G089-rational-sign-replay.py) · [Output](G089-rational-sign-replay.out).

## G85. Rank 13 and the high-pressure part of rank 12: the mixed radial witness

Under the preceding G81/G84 hypotheses, ranks \(\ge13\) are now excluded throughout the \(\chi_4\) contact region and rank 12 can occur only at \(.455<b<.49\). This is a restricted contact comparison, not a complete profile solution. It differs from G84 in that the angular test is neither the mass nor the shape-tensor function. The angular mean is controlled by a **third** observable.

Here are the additional closed pressure strips excluded. The upper radii are again R94 (16.7 in rank 13, 15.9 in rank 12). The h entries follow from R95 through .50 and S83 thereafter.

    n   b₀       b₁       h
    13  .47      .49      2.08
    13  .455     .47      2.24
    12  .52      .5548    1.81
    12  .50      .52      1.83
    12  .49      .50      2.00

Replace D in the added term of G84 by the following expression. Use R96's \(\mu,A_*\) and
\(W=.39941512-T,\ \omega=m-.60058488,\ f=W-L/n+.537976\mu\).
For any \(\lambda>1,\alpha\) and smooth radial \(\phi\), take
\[
 D=u\left[2\phi(W-\omega)-(W-\omega)^2
       -\frac{n+4}{2(n+2)}\frac{\lambda}{\lambda-1}(\phi-\alpha f)^2\right]
 -\frac{J_3}{4(n+2)}(r\phi')^2
 -L\frac{n+4}{4n}.537976\,A_*\lambda\alpha^2.
\]
Then \(E[D/L]\le0\) by (79.2), since \(a\le A_*\) and \(J_3\ge G/u\). To see the freedom of this test directly: subtract the nonnegative angular mean of \([\phi-E_\sigma\phi-(W-\omega)]^2\) from the angular variance of \(\phi\), apply the fourth-eigenvalue estimate after isolating degree two, and use \(\|\Pi_2\phi\|^2\le\lambda\alpha^2\|\Pi_2 f\|^2+\lambda E_\sigma(\phi-\alpha f)^2/(\lambda-1)\). This does not require the angular mean of f, since its constant disappears.

The ROWS literal of G089-rational-sign-replay.py gives \(n,b_0,b_1,h,\mu,A_*,\lambda\), then the vector \((a_0,a_1,c_0,\ldots,c_6,\alpha)\) of exact decimals, then the same G84 vector of 48 integers including \(0\le\theta<1,\ z=0\). With G82's s, take
\[
 \phi=a_0 W+a_1 L+\sum_{i=0}^6 c_i s^i,\quad
 r\phi'=(a_0+a_1(n-t))L+r s'\sum_{i=1}^6 i c_i s^{i-1}.
\]
The expression is concave in \(\omega\), so it suffices to test 0 and .01706 by G81. Pressure interpolation is unaltered. All G84 scalar conventions apply; \(r^3J\) still clears the denominators, since the polynomial component of \(r\phi'\) has denominator \((r+4)^7\). The radial degree is \(\le89\) as in G84. In the Taylor perturbation use \(|s|<3,\ |s'|<1.05,\ |a_0|<.6,\ |a_1|<.04,\ |c_i|<.30,\ |\alpha|<.22,\ 4<\lambda<10\). Thus \(|\phi|<335,\ |r\phi'|<11000,\ |\partial_L(r\phi')|<13,\ J_3<4000\); the first derivatives of D with respect to L and T are each \(<10^8\) in modulus on the error neighborhood (the expressions above are used directly, not differentiated after approximation). This adds less than \(10^{-8}\) of total error within the \(10^{-6}\) reserve.

Use the same radial degree 96 and angular degree four as G84. The G85 replay floors the G83 contribution and the added \(\theta D\) contribution separately before summing, still downward. The degree-96 \(Jv\) coefficients again exceed .000015 times those of J, and angular bisections of depth at most seven suffice for normalized coefficients above \(10^{-5}\) (G089-rational-sign-replay.out). This proves the strict signs and hence the stated exclusions.