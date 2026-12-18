# B103. Near-unit angular reserve in the moderately concentrated low-angle sector

In R193's pressure pair with \(.10\le b\le.15\), assume \(.8\le s\le1.4,\ x\le.152,\ p=\max_i\alpha_i\ge.40\). In addition to the R193 nodal height, radial term and \(.700{\cal B}_1G\), there is a separate strict reserve of **\(.014V\)**. This is an angular estimate for use once, not a completed new derivative or pressure exclusion.

The finite rank bound of R27 gives
\(x\ge p^3+(b/2)(1-p^2)^{3/2}\); thus \(.102<x\), \(p<.492\). In the R193 entropy notation, \(r\le p,\ V\le x(p-x)\le.0517\). One may use \(\omega=.565\) through \(z=1.75\), since the upper argument in the clipping inequality there is \(<.629\). Replace .534 by .492 and hinge cut 2.34 by 2.54 in R193. With the original two slopes \(1.46,1.79\), the six column lower bounds (same order as R193) become
\[
 \begin{array}{c|rrrrrr}
 i=0&.98704&-.03154&.05332&-.01184&-.01017&.00786\\
 i=2&2.43993&-.11076&.22016&-.21874&-.05898&-.01508 .
 \end{array}
\]
The companion encloses the integrated moments with opposite 64th/65th Taylor bounds and rational bounds for \(\sqrt\pi\).

For \(s\le1\), \(T=1-\tau\in[0,.22]\). The scaled \(L_1\) moment is bounded below by
\((1-.54T)(.9558+1.69T)\ge.9558+.97T\):
use \(\sqrt\tau\ge1-.54T,\ u\sqrt\tau=\sqrt{1+T}\ge1+.45T\) in the affine moment expressions (the product also has a nonnegative discarded quadratic). The scaled \(L_2,L_4\) moments increase by at least \(3.15T,16.4T\), respectively, relative to their values at \(\tau=1\). Indeed the cubic's derivative is at most its value at .78, \(<-3.15\). In the quartic-and-higher derivative divide by \(\tau\) and drop the higher negative terms; the remaining convex quadratic is \(<-16.4/.78\) at both endpoints. The \(Q\) moment is nonnegative (scale the hinge by \(\tau\), use the unscaled \(\omega\), and use the positive unscaled moment). Consequently
\[
 m\ \ge\ .98704+.10x(.9558+.97T)
       -.01184(x/.152)^2-.01017(x/.152)^4
       +3.15 x^2T+16.4x^4T .
\]
To lower bound it by \(.9795+.088T\), the two net coefficients of \(x^2,x^4\) are negative on \(0\le T\le.22\); hence check the endpoints .102,.152 for x and 0,.22 for T. The nodal chord coefficient \(C_2\) from R193 is bounded by \(.316+.28T\): the two clipped moments are convex in \(\tau\), and the endpoint comparisons are \(C_2(.78)<.3745,\ C_2(1)<.316\). This uses the same degree-60 upper Taylor bound under the cutoff; the exact companion checks the directed endpoint inequalities. The radial chord cost is \(<.00568\) in \({\cal B}_1G\) units by R193, since \(s\ge.8\). Subtracting both costs leaves at least \((.01434+.05306T){\cal B}_1G\) beyond the baseline .700. Now \({\cal B}_1G/V=\tau^2\sqrt{2-\tau}\ge(1-T)^2\), and the polynomial \((.01434+.05306T)(1-T)^2\) has its minimum on \([0,.22]\) at an endpoint. Both exceed .014.

For \(s\ge1\), \(u=1/s\in[5/7,1]\). The signed linear moment coefficients in both rows are positive and \(b\ge.10\). Test \(x=.102,.152\) after using \(b=.10\), preserving the linear-in-x term rather than using independent endpoint bounds for xb and \(x^2\). The other terms are concave in x after replacing the positive \(Q\) of the first row by zero and bounding the negative \(Q\) of the second using \(r\le.492\). This gives \(m\ge .9795-.03556(1-u)\) and \(c_1\ge1.089\). With \(v=1-u^2\ge1-u\), Jensen in R193 yields the angular gain at least \(.75[.9795+.07394 v]\) times \({\cal B}_1G\). Here \(C_2\le.316\), \((\tau^{5/2}e^{-v})'\le.83\) on \(0\le v\le.49\), and the radial cost is \(<.00347\). Hence the excess in \({\cal B}_1G\) units is already \(>.0165\) at \(v=0\) and increases with v. Finally \({\cal B}_1G/V=e^v/s\ge1\) since \(s\le1.4<\sqrt2\).


### Without the maximum-coordinate lower bound

The same near-unit argument gives **\(.013V\)** on the entire region \(x\le.152,\ .8\le s\le1.4\), with no hypothesis \(p\ge.40\). Indeed \(x\ge b/2\ge.05\) by R27, and the upper bound \(p<.492\) used above still holds. In the scaled lower estimate test \(x=.05,.152\) instead, giving \(m\ge.9795+.061T\); explicitly at the smaller x the constant is \(>.9904187\) and the T coefficient is \(>.01282\), which gives the bound at \(T=.22\) as well as at zero. The resulting excess over \(.700{\cal B}_1G\) in V units exceeds \((.01434+.03281T)(1-T)^2\), whose endpoint minimum exceeds .013. The unscaled \(s\ge1\) argument is unchanged after testing \(x=.05,.152\), since the two smaller-x moment bounds still dominate. This is the same rebate as above on a larger sector, not a second rebate on their overlap.
