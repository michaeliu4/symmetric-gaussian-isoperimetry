# B023. Audit map: exact Gaussian half mass in dimension three

**Internally checked statement.** The minimum over all centrally symmetric measurable sets of Gaussian mass (1/2) in (\mathbb R^3) is (J_3(1/2)) in Gaussian probability-perimeter units. The minimizers are the centered ball and its exterior, up to null sets. Multiply perimeter by (\sqrt{2\pi}) for the problem record’s convention. This is one mass in one ambient dimension, not the full prescribed-dimensional conjecture.

## Proof and checks

- [V29](V029-THREE-DIMENSIONAL-HALF.md) gives the proof and the cold-read addendum. It inherits [Milman's orthant reflection and planar classification](https://arxiv.org/html/2611.12456v1), and [BCJ's normal signs and circular-order rigidity](https://arxiv.org/html/2610.15133v1). These do not independently imply the three-dimensional assertion.
- For mixed coordinate signs, the [planar down-set and mixed-tube modules](R017-022-PLANAR-AND-MIXED-MODULES.md) are used with the new whole inward-normal integral in V29 §1 instead of the old Chen-dependent R20 proof. The normal-integral constant and angular endpoint estimates were checked by Root and Reflections; Geometry and Variations independently cold-read the mixed chain and its constrained slope/facet analysis. Variations independently read the downward planar lemma, including equality and the admissibility of Milman's instability test in the downward class.
- In the common-sign case one can orient to a decreasing down-set. The [compact-convex slice and scalar estimate](V028-RANK-THREE-CONVEX-HALF.md) combines the planar disk branch with the [rotational meridian identities](G007-008-ROTATIONAL-MERIDIAN.md). The longest-axis order guarantees no mass jump at a cap, while the Wronskian proves convexity and finite extent even without assuming them. Geometry and Reflections independently read that bridge and the strict scalar margin, and Root checked its algebra and the primary-source hypotheses.
- Equal relative perimeter in every equipartition orthant transfers the ball/exterior characterization to the original minimizer. Opposite types across an adjacent mirror create a positive boundary cost there and so cannot occur.

The proof uses geometric and one-dimensional analytic arguments, with rational bounds for scalar Gaussian quantities. It does not use Viana or Chen, and it does not assert external validation or literature priority.

## Separate pressure comparison

[The rank-seven half lower bound](RANK-R042-RANK-SEVEN-PRESSURE.md) is a different result: it excludes dependence on seven or fewer Gaussian coordinates for any set attaining the infimum over all dimensions at half mass. It uses [the new dilation pressure test](R047-DILATED-INWARD-FRONTS.md) and the earlier phase-field width chain, not the three-dimensional exact proof. It does not settle the dimension-free infimum or classify finite-rank minimizers generally.
