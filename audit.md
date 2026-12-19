# Cross-checks for the count

## Geometry and signs

The transformed drift is fixed by **two** conditions: $X$ satisfies $(\rho X')'=-\epsilon\rho X$ and the logarithmic derivative of the pulled-back weight is $(-\epsilon X-X'')/X'$. They agree using $P'=p_x(X)P$. In particular the drift $m$ used in the left Volterra kernel is positive over most of the interior, whereas its exterior sign is negative.

One check at the first turn is $U''=-(1-\epsilon)U<0$ there. For $P=1$ outside the minimum this sign is reversed because $U<0$; an exterior first crossing could not turn back. The exterior $P\le1/2$ estimate uses an interval of fixed length **after a hypothetical first hit**, not a bound that assumes $y$ stays of order $R$ throughout the tail.

At the moving minimum we also checked (10) by eliminating a local cubic Taylor coefficient, independently of the logarithmic-derivative argument. Without the term from motion of the minimum the local jet test fails. The source $G$ is nonzero and the resolvent cannot supply a homogeneous nonzero mode with $j=0$ in the counted region. $1+z=0$ is outside this region.

## Uniformity

- The right boundary solution used on the exterior has a unit boundary value. The total slope cannot become small by cancellation: the signs of the real and imaginary parts follow from the **sesquilinear** flux identity, but the Green source integrals are **bilinear**. Introducing a conjugation in those integrals would destroy analyticity.
- At unbounded imaginary parts, using only the potential term $\Re z\int \rho|l|^2$ would not gain $\sqrt{|z|}$. The short-interval test in §7 forces derivative energy even if the spectral parameter is almost imaginary. Its coefficient bounds are local at the peak, not near the symmetry endpoint.
- The envelope error $O(b)$ is absolute until §11. There $b=O(\exp(-cR^2))$, whereas the smallest leading term needed on the growing disk is bounded below by $\exp(-C_A H^3)$. One cannot reverse the order and infer relative accuracy out to infinite height.
- At the original left endpoint the Gaussian solution has a different derivative from the Neumann one. Its homogeneous error in (18) starts at $-n(R)$; the integral kernel estimate includes the interval before the first turn and keeps this initial term. The mass estimate uses the value at the left, not just the local slopes at the peak.

## Endpoint algebra

An alternative expansion uses $T_0=2H/\pi$ and $d=(\log T_0+4C_*)/\pi$. Substitute $T=T_0+O(\log H)$ into (28), then repeat once, to get
$$
 T=T_0+d-\frac{2\sqrt2}{\pi\sqrt H}
                 +\frac{d}{2H}+O(H^{-1}).
$$
This time even the unbounded coefficient of $1/H$ is retained. Taylor-expanding $T\log T$ gives
$$
 2\pi N_\epsilon
   =H T_0+Hd-\frac{2\sqrt2}{\pi}\sqrt H+\frac d2
            -\frac{T_0\log T_0}{2}-\frac{d\log T_0}{2}+\frac{T_0}2+O(1).
$$
This yields the same two logarithmic terms as keeping the exact $\log T$ to cancel the height-dependent phase in the paper. The endpoint test additionally compares the gamma model using two forms of its leading moment at different precision. The integer count convention is open at height zero (initial phase $-\pi$) and closed at the upper modulus crossing. Numerical floors are diagnostics, not interval enclosures; the written count allows an absolute bounded rounding error even for an exact endpoint coincidence.

