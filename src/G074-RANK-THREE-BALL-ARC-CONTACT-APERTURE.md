# G074. Exact contact aperture on the prospective rank-three ball arc

The disk/ball tie and an open portion of the rank-three ball branch are established by [S080](S080-ENTIRE-DISK-ARC-AND-BALL-ONSET.md). We narrow what remains between that tie \(c=\tau_{23}\) and the next χ-cylinder comparison \(a=\tau_{34}\); this is not a proof of the entire ball branch. Use the dimension-free value \(I_\infty\) and probability perimeter. Let \(b_i(m)=-j_i'(m)\), \(H_i(m)=j_i(m)/(1-m)\), \(R_i(b)-(i-1)/R_i(b)=b\), and \(A_i(b)=H_i(F_i(R_i(b)))\). The exterior inequality [S059](S059-REAL-EFFECTIVE-RANK-RADIAL-TRANSFER.md) is strict in the nonround case. Both \(H_i\) and \(A_i\) are strictly increasing, and \(A_i(b)\) strictly increases with rank at fixed positive \(b\).

If a strict deficit to \(j_3\) occurs on \([a,c]\), its supremum \(m_*\) lies strictly below \(c\) by S080 and strictly above \(a\) by continuity. Thus \(I_\infty(m_*)=j_3(m_*)\), and the rank-three profile is exact immediately to the right. The last-departure argument of S080 and finite attainment [G029](G029-OFF-HALF-FINITE-ATTAINMENT.md) yield a smooth compact convex centrally symmetric minimizing factor at \(m_*\), with pressure \(0<b\le b_3(m_*)\). It is still minimizing after adjoining free Gaussian lines. A smaller rank is impossible by exterior hazard and monotonicity in rank. At rank three the same comparison reads
\[
 H_3(m_*)\le A_3(b)\le A_3(b_3(m_*))=H_3(m_*).
\]
Equality forces the round centered ball. Its squared radius lies strictly in \((2,4)\), so the local BV stability [S051](S051-QUADRATIC-LOCAL-STABILITY-OF-CYLINDERS.md) excludes the approaching deficits after padding into one fixed finite dimension. The monotone cap below excludes all ranks \(k\ge17\). For ranks \(4\le k\le16\), the round comparator is strictly above \(j_3\) in \(a<m\le c\), by the [single-crossing comparison](RANK-SCALAR-AND-ENVELOPE-MANUSCRIPT.md) and the verified scalar separations below. Hence a departure must exhibit a **nonround** contact of effective rank \(4\le k\le16\) with
\[
 P=j_3(m),\qquad a<m<c,\qquad A_k^{-1}(H_3(m))<b\le\min\{b_3(m),2/\sqrt{k+1}\}.
\]
This argument does not assume all fixed-ambient winners have a free Gaussian line. It applies to the dimension-free value which the fixed-dimensional minima agree with on the arc once its benchmark wins. Near the lower tie, one may keep the legitimate rank-four sphere when proving a future endpoint theorem; a compact comparison must not rule it out by assumption.

## Exact hazard and rank apertures

Write \(C_k=A_k(2/\sqrt{k+1})=\rho_k(\sqrt{k+1})/(1-F_k(\sqrt{k+1}))\), strictly decreasing in \(k\) by S53. For each \(k\) only masses with \(H_3(m)<C_k\) need be checked for (74.1). In particular \(C_{17}<1.37670<1.382488<H_3(a)\); at \(c\), \(C_{11}<1.43210<1.44157<H_3(c)\). Thus the only higher ranks requiring a comparison anywhere are **4–16**, and only **4–10 at the upper knot**. Explicit safe rational relaxations follow. The second column is a strict lower bound on \(b\) over the entire indicated arc, the third is a strict lower bound at \(m=c\), and an entry in the last column excludes all \(m\) at or above that entry. In each case retain the upper cap of (74.1).

| \(k\) | lower \(b\) | at \(c\) | excluded from |
|---:|---:|---:|---:|
|4|.576|.666| |
|5|.556|.646| |
|6|.542|.632| |
|7|.530|.620| |
|8|.521|.611| |
|9|.514|.603| |
|10|.507|.597| |
|11|.502| |.64171|
|12|.497| |.63604|
|13|.493| |.63094|
|14|.489| |.62634|
|15|.486| |.62215|
|16|.483| |.61831|

For scalar verification, \(.617634<a<.617635\) from \(j_4-j_3<-2.5\cdot10^{-8}\) and \(>4.5\cdot10^{-9}\) at the two endpoints. Thus \(H_3(a)>1.382488\); G73 gives \(H_3(c)>1.441570\). Substitution of the second and third columns into \(A_k\) gives respectively upper bounds \(1.382484\) and \(1.441564\) simultaneously. For the last column, respective strict upper bounds for \(C_{11},\ldots,C_{16}\) and strict lower bounds for \(H_3\) are
\[
 (1.432097,1.420264,1.4097185,1.400242,1.391665,1.383853),\quad
 (1.432110,1.420284,1.409722,1.400256,1.391681,1.383861).
\]
These small scalar checks may be made by \(\rho_{k+2}=r^2\rho_k/k,\ F_{k+2}=F_k-\rho_{k+2}/r\), starting at \(1,2\); on \(0\le r\le\sqrt{18}\) use the exponential series through degree 85 in \(r^2/2\) and its integrated version with the next alternating term for the remainder. The indicated quantiles can be bracketed to \(10^{-10}\) by monotonicity, and \(\sqrt{2/\pi}\) to \(10^{-18}\) is sufficient. The cutoffs delimit the remaining problem; none of the nonround higher-rank competitors are eliminated by this table below their cutoffs.

Independent audit: the coordinator recomputed the two χ₃/χ₄ crossing signs, all thirteen pressure floors, seven upper-knot floors and six mass cutoffs with outward-enclosed arithmetic. At the lower endpoint .617634 the gaps jₖ−j₃ for k=5,…,16 are all >.00032625 (including the tight k=5 row). Thus single-crossing alone proves the required strict round comparisons through rank 16 without relying on the global ordering of adjacent knots. These are benchmark and aperture checks, not any claim excluding nonround ranks 4–16 where still allowed.
