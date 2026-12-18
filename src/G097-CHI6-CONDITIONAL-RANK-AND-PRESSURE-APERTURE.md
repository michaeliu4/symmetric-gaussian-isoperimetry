# G097. Initial rank-six contact aperture, conditional on the preceding knot

Use larger-side mass \(m\), normalized Gaussian perimeter, and the notation of [G091](G091-CHI5-CONDITIONAL-RANK-AND-PRESSURE-APERTURE.md). The new rank-six/seven knot is \(a=\tau_{67}\), approximately .58071873746 (41.9281263% smaller-side mass); \(c=\tau_{56}\), approximately .58908949822. **Premise:** \(I_\infty(c)=j_6(c)\). This packet isolates a first finite aperture but does not itself prove either this premise or the whole rank-six phase.

If the rank-six curve has a strict deficit against the dimension-free infimum on \([a,c]\), run the same last-contact argument as G091. If the right endpoint could be the last contact, take a sequence with nonpositive deficit derivative from its left as explained there, or use the strong local onset once established. The limit is a smooth compact convex core by G029, with \(P=j_6(m)\) and \(0<b\le b_6(m)\). S059 excludes ranks below six by the exterior hazard bound, strictly unless the core is the sphere in its own rank. In rank six the equality case is just the sphere, and its \(\chi_6\) squared radius throughout the interval lies in \((5,7)\). The strict local BV stability S051 therefore excludes a strict deficit sequence tending to that sphere in the common finite ambient dimension from G029. Higher round ties are impossible at \(m>a\) by the ordered crossings. At \(m=a\) the round rank-seven sphere is a legitimate tie, and arbitrary equality cases are not yet classified.

For all nonround rank \(n\ge7\) contacts the exterior comparison and ordinary stability give
\[
 A_n^{-1}(j_6(m)/(1-m))< b\le \min\{b_6(m),\,2/\sqrt{n+1}\}.
\]
The rational [checker](G097-chi6-aperture-replay.py) and [output](G097-chi6-aperture-replay.out) bracket \(a\in(.58071873,.58071875)\), the \(\chi_6\) radius of this mass in \((2.45662286658,2.45662286661)\), and \(j_6(a)/(1-a)>1.30501136\). The edge hazard in rank 35 is \(<1.30429819\) and it decreases with rank by S53. Hence **only ranks 7–34** can obstruct this next phase. The following strict pressure floors are uniform in \([a,c]\):
\[
\begin{array}{c|rrrrrrr}
n&7&8&9&10&11&12&13\\\hline
b>&.41032&.40151&.39422&.38805&.38274&.37811&.37402\\
n&14&15&16&17&18&19&20\\\hline
b>&.37037&.36709&.36411&.36140&.35891&.35662&.35450\\
n&21&22&23&24&25&26&27\\\hline
b>&.35254&.35070&.34898&.34737&.34586&.34443&.34308\\
n&28&29&30&31&32&33&34\\\hline
b>&.34180&.34059&.33944&.33834&.33729&.33630&.33534
\end{array}
\]
The upper cut is \(b<.44930\) by the independent [rank-five/six knot](G097-chi56-independent-knot.py) [bracket](G097-chi56-independent-knot.out). The remaining ranks 29 through 34 are impossible respectively for masses at or above .58829, .58682, .58542, .58408, .58280, and .58157. Every listed scalar sign was checked with rational Taylor brackets and exact quantile bisection. The S059 strict lower pressure estimate and this table do not rule out any of the listed effective ranks across their entire pressure range.

The independent knot checker uses Machin's arctangent identity for \(\pi\) (then rational integer square-root brackets), integrated alternating Taylor bounds for \(\chi_5\), and the closed even-rank \(\chi_6\) formula. It also independently bounds the \(\chi_6\) radius at \(\tau_{56}\) within \(10^{-47}\) of the rational center used in the rank-six contact packet, without rounding the actual contact equality.

The required right endpoint is now proved in [S102](S102-ENTIRE-RANK-FIVE-CYLINDER-ARC-AND-RANK-SIX-ONSET.md).
