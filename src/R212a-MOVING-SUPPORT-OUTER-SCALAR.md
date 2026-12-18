# R212a. Moving support at all large radii

R212, same assumptions and conclusion, except that for \(x\le.38\) one may take an arbitrary threshold \(\theta\in[.93,.96]\) in place of .96 in the displacement and in \(\beta=\operatorname{clip}((z-.20)/(\theta-.20),0,1)\). In particular this is the scalar **value** bound for T158's moving threshold, not a claim about its derivatives.

For \(z\ge.96\) there is no change. Elsewhere use \(\widehat z=.20+.76\beta\ge z\) in the centered square. In the displacement loss bound
\[
 (\theta-z)_+(xz-a)\le .76(1-\beta)(x\widehat z-.075).
\]
In the open range this uses \(\theta-z=(\theta-.20)(1-\beta)\). Below .20 first replace z by .20 by monotonicity as in R212; at saturation the loss vanishes. In the middle calculation keep the actual r polynomial in \(\beta\), forget the angle cap and take \(x=0,.38\) by concavity. Use the same transformations as R212, replacing the Z ranges by the unsplit \([0,1]\) beta range. The three minima in the order of R212's last table exceed \(.439,.453,1.421\).

For \(s\ge4\) apply the second proof of R210a using \(L=2.10\), debit \(.169s(s-L)\), i.e., independently of which clipping parameters were used in the main part of R210a. In that computation use free r, not beta. The t-index-at-least-two minima now exceed \(.00124,.000778\) respectively. The argument continues to charge the full constant pressure denominator, with no second angular debit.