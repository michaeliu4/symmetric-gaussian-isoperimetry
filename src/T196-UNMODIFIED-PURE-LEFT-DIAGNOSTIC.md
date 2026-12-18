# T196. A pure-side negative control for the unmodified k16 trial

**Scope: local diagnostic.** There is an actual integer-multiplicity spectrum and symmetric third-order jet failing the **specific post-Gauss singleton** estimate in the pure-left sector of the proposed k16 field. The sign below is rigorous over the V174 pressure interval, including its actual offset. This is not a failure of the scalar estimate, of a derivative argument permitting a different multiplier, of an integrated inequality, or of a geometric conjecture. No existence of a global minimizing contact with these data has been shown; the exercise does **not** check every available moment restriction on such a contact.

Take T192's \(b,s,x,z\) regime except that **\(z>z_0\)**, so that the mixed gradient sign does not apply. Use
\[
 t=.679,\quad n_o=35,\quad w=1-t^2,\quad r=\sqrt{w/n_o},\quad
 \alpha=(t,r,\ldots,r),\quad x=t^3+wr,\quad s=.99999 .
\]
Use T192's \(\tau,z_0\) with the literal transition start .25820, and put \(z=z_0+.0001,\ a=z/(t+n_o r),\ y=a/b\). Here \(x=.37992735\ldots,\ a=.19116809\ldots,\ .75435<y<.76215,\ d=36,\ da^2=1.31562873\ldots<1.318\). These meet the R185 rank ceiling and T192 counting/support restrictions, including corrected S80 (even with \(L=0\) on its upper side). This is only an admissibility statement for those named outer restrictions. Stronger dimension-specific or linked inverse laws can matter; any exclusion by them should be recorded before inferring an obstruction to the actual problem.

At \(\xi=.457\) take the T187 singleton \(v_*=t+w\xi,\ v_j=r(1-t\xi)\), with the remaining Codazzi components zero outside this symmetric block. Then
\[
 \partial_i s=1,\quad l=a(w-tn_o r)\xi,\quad d_1=tw(t-r)\xi,\quad
 K=v_*^2+3w(1-t\xi)^2-1.
\]
The signed T187 Gauss summand multiplied by .04675 is \(-.01668696\ldots\); the non-K hinge part
\[
 \dot\nu\,g(t)w\xi+\nu g'(t)(w\xi)^2+
      2\nu\frac{g(t)}{t-r}w(1-t\xi)^2
\]
is \(+.21021319\ldots\). In the pure arm \(r_{\rm blend}=1,\ F=0,\ c=.053+.10(s-.94),\ c_s=.10,\ c_x=c_z=0\). There is no height decrement, including for any T181b-type correction vanishing on the pure side. The full local score is exactly the sum of these two numbers (before rounding), plus
\[
\begin{split}
 &P_0'+D_f-.22^2-\frac{(.155+.47s)^2}{1-bst}\\
 &+\left(P_0/s+D_f-.006-\nu t g(t)\right)K\\
 &+c[-((s^2-1)z+abs)K+2bs(zx-a)+2(s^2+bsx)l+3bs(z+l)d_1]\\
 &+s c_s[bs(zx-a)+(s^2-1+bsx)l].
\end{split}
\]
Here \(abs=a b s\) and \(P_0=s(.128-.024s+.1039s^2)\). This is the original signed estimate: no collapse, surrogate counting mass or divided-difference loss.

The coefficient of \(D_f\) is \(1+K>0\). V174 at \(y=1\) gives \(D_f<-.048384-.045/\sqrt{15}-.0105<-.07050\). Returning to \(y=a/b\), use \(\partial_B D_u>.21\) at fixed b as in T189; thus \(D_f<-.07050-.21(.25083)(.25083-a)<-.07363\). With this looser upper bound the score is below **−.00067** on all \([.25083,.25342]\) by the rational intervals in T196.py. Its sole radical rule uses integer square roots and \(10^{-20}\) resolution; final score bound \(-.00067179698\ldots\). The 16 subintervals only bound rounding/dependency in a single-variable expression, and no information about locating the contact inside the pressure interval is required.

**Repair idea, not a claim.** On this jet \(U=bs(zx-a)+\delta l>0\) while \(l-3z_0'd_1<0\). In T176 replace c on the pure side by \(c-\min\{g_0(z-z_0)_+,h_0(1-s)_+\}\) with positive constants. Its derivative term gains either \(-g_0(l-3z_0'd_1)U\) or \(h_0sU\), plus the effect of lowering c itself. Both arms preserve all scalar terms identically and meet the old field at both \(s=1\) and \(z=z_0\). No joint-sector claim follows from this observation.
