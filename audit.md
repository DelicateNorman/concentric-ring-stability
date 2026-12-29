# Checks on the axial stability count

## Definition and comparison

- Each uniform circular wire is a fixed external mass distribution. Laplace's equation is used only near the axis, where the matter is absent. In a full-period description the trace is $(\operatorname{tr}M)^2-2$. Using a strict full-period trace cutoff would remove the interior points with half-period trace zero. The half-period convention in the question preserves them. At either boundary the nonzero entry $2bf$ excludes a scalar monodromy.
- The endpoint diagonal transformation has determinant one. Its values at the two endpoints differ, so the angular transition matrix for a single quarter need not be conjugate to the corresponding physical-time matrix. Reflection at the turning point cancels the two factors there. The change at the initial crossing then acts by similarity.
- An independent calculation of (3) uses the axial acceleration $F\,d(F\cos\theta)/d\theta$ at unit amplitude and $V''$ from its negative derivative divided by $\cos\theta$. This is the calculation in identity.py. It avoids the intermediate transformation to the axial coordinate in Section 2.
- The interpolating potentials in Section 3 need not come from positive mass distributions. The Wronskian argument compares their initially vanishing solutions with the positive solution for the larger potential, retaining positivity of both final data. This guarantees the angle branch used in differentiation.
- The radius-ratio constant comes from the bound on the variance of the normalized force slopes. At equality the slope derivative can vanish at just one height, so its integral over a positive range of heights remains strict. Above the constant a two-point distribution defeats the sufficient monotonicity condition. This leaves the actual onset of multiple bands undetermined.

## Separated systems

The ratio conditions apply to fixed finite $n$. Multiplying them controls nonadjacent rings without any common rate of scale separation. For the example $m_i=r_i^p$ the two small parameters are powers $\epsilon^{3-p}$ and $\epsilon^{2p-3}$. The endpoints $p=3/2$ and $p=3$ are excluded from this example.

At the intermediate scale the $L^2$ estimate on $sP_i$ is bounded, while the same estimates for still smaller rings vanish. This distinction is needed before squaring the sum in $K$. In the rescaling $\theta=(\epsilon/\ell)y$ the factor $\epsilon/\ell$ is independent of $\xi=A/\ell$. Thus the rescaled integral has no moving endpoint under the logarithmic amplitude derivative. The density acquires coefficient $\delta^2/(\epsilon^3\ell^3)=1$. Its mass is $3\pi/(64\xi^3)$ and the mass derivative is $-3$ times this quantity. The bounded first moment tends to zero, controlling the replacement of the solution by its initial value in the endpoint integrals.

The argument for smaller gap amplitudes uses $(A/\epsilon)D^2=(\ell/A)^3$. Both candidates in the minimum used there diverge, even along sequences with changing order between them. The compact-range convergence is with one derivative, so no additional pairs of edge crossings can accumulate near a simple limiting edge. A separate subsequence argument excludes bands outside those compact ranges.

## Interval certificate and independent diagnostics

The lower row of the interval transfer starts with $hI$ in its first entry. The tail bound for this entry has $6h$ in the denominator. Both diagonal entries share an enclosure although their exact values can differ. Multiplying the intervals by the two previous endpoint balls encloses each new coordinate independently. The mesh rejection condition is checked at every step.

The two-ring signs are unchanged between the ball check and the direct numerical evolution in physical time. Changing the prescribed sign or increasing the claimed margin at 40, reducing the outer mass at 40, and assigning a stable sign pair at 100 all fail the checks. A deliberately coarse mesh also fails. Failure of a margin alone makes no assertion about instability.

The direct evolution uses the axial crossing speed divided by the amplitude as frequency unit. Two integrations at relative tolerances $2\cdot10^{-11}$ and $2\cdot10^{-13}$ give endpoint differences below $10^{-7}$. The axial turning errors and quarter-transfer determinant errors also stay below this threshold. Independently locating the two trace thresholds for a single ring gives approximately 1.3220012 and 4.9618555. The numerical roots for two rings need not exhaust every edge. Only the finite comparisons are certified for this example.

The four-ring diagnostic integrates on $-120\le\log\tan\theta\le40$ with radii $(R^{-2},R^{-1},1,R)$ and squared radii as masses. At $\xi=0.6$ the largest endpoint error against (10) falls from about $0.57$ at $R=10^3$ to $0.001$ at $10^{12}$. The corresponding derivative error from centered differences falls from about $2.49$ to $0.005$. This is a check on the limiting scale and normalization. It gives no effective threshold for Theorem 2.

## Sources and search

Section 8 distinguishes the known one-ring observation from the multi-ring question. We inspected the discussion of Family 1 and the stability index in the journal PDF of Broucke and Elipe, the journal abstract of Bountis and Papadakis and Section 7 of the arXiv PDF of Sidorenko. A conference abstract by Papadakis and Bountis on the circular Sitnikov problem also concerns equal masses on one circle. The two-primary case has a different transverse system.

Searches for ring gravity, axial oscillations, circular Sitnikov motions, multiple polygons, concentric wires and transverse stability in the literature and Physics Commons did not locate this count for several rings. The search cannot certify novelty.
