# T81. Rank-three pressure gate without the earlier anisotropy cap

In the strictly positively curved setting of S30–31, b>0, put z=α, M=p₀ as in T80. A sufficient condition for roundness is

    u/b ≥ 2/(1−z)−z                 everywhere.                       (81.1)

This weakens S31's earlier sufficient inequalities, without an upper cutoff for z other than z<1. No stability assumption is needed. There is currently no argument that all relevant contacts obey it.

**Proof.** S31 gives at z>0
    Δz=−b H z(1−z)+[|∇z|²−∇z·∇M]/z+(1−z)²G/2,
    |∇M|²=zG,      ΔM=(1−z)G/2−uH z .
Let r=1−z(1−z)/2, p=(1−z)²/(2r), Φ′=1/p and F=Φ(z)−M. Put A₀=p−z p′>0 since p is strictly decreasing. Substitute ∇z=p(∇F+∇M) into ΔF. This gives
    ΔF=zH[u−b(1−z)/p]+(A₀/z)|∇F|²+[(2A₀−1)/z]∇F·∇M + G J ,
    J=A₀−1+r−(1−z)/2
     =[r−(1−z)][r−(1+z)/2]/r + z(1−z)² r′/(2r²)
     =z²(1−z)²(5+z²)/(8r²).
The first term is nonnegative by (81.1). The key simplification is that the first-order drift coefficient (2A₀−1)/z extends continuously even through z=0, since p(0)=1/2. Dropping the nonnegative quadratic gives a subsolution inequality for an ordinary smooth uniformly elliptic drift operator on the whole surface by continuity; on open patches z=0 one also has ∇M=0. The strong maximum principle makes F constant, whence z² G=0 everywhere. On any open patch z>0, X would vanish, forcing an open patch of a sphere by constant |x|, impossible there. Thus z≡0 and the compact connected solution is a sphere, centered at zero by H=u−b.

**Metric connection.** In the [dual-body Gauss coordinates](R070-DUAL-BODY-AND-GAUSSIAN-PRODUCT-STABILITY.md) let B=A⁻¹ and C=B_g=w(H B−I), w=e^{−t/2}, be the second fundamental form of the dual. It is e^ℓ B², so C as a metric is conformal to the primal first fundamental form. Consequently K_C=e^{−ℓ}(K−Δℓ/2)=e^{−ℓ}[q/2−G/8+ℬ/2], as also observed by the parent. Moreover the pointwise conformal lower bound c=min e^ℓ gives C≥c(2r₀B−r₀²I) for every real r₀, by completing a matrix square. Integrating the support-form inequality along great semicircles against sine, using evenness, and optimizing r₀ gives g≥c u². Finally (2π)^{3/2}P(1−EG/2)=∫g dA=3V(Kbody,Kbody,Ldual), by mixed determinant symmetry ∫g det B=∫u tr(cof(B) C)/2=∫uH w dA/2 and E(2−uH−G)=0. These relations do not supply (81.1).

Internal check: the pressure guard, rational drift and its smooth extension through z=0, and the metric and mixed-volume comparisons were verified. The guard is an additional pointwise hypothesis not established for every disk contact.
