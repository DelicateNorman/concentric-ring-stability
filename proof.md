# Axial stability through concentric rings

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

A particle released from rest on the common axis of several massive rings oscillates through their center. When it moves slightly off axis, the in-plane force can either amplify the displacement or pull it back. How many times can the linear stability of one oscillation change as the release height increases?

## Question

Let $n$ fixed uniform circular wires of positive masses $m_i$ have a common center and lie in the same plane, at radii $0<r_1<\cdots<r_n$. Use Newtonian gravity with $G=1$. On the perpendicular axis the gravitational potential per unit mass and the axial equation of a test particle are
$$
 V(z)=-\sum_{i=1}^n\frac{m_i}{\sqrt{r_i^2+z^2}},
 \qquad \ddot z=-V'(z).
$$
At amplitude $A>0$ take the periodic solution from $z=0$ with positive initial velocity and upper turning point $A$. Denote its period by $T$. Let $M(A)$ advance the data $(q,\dot q)$ from $0$ to $T/2$ in the scalar transverse equation
$$
                   \ddot q=\tfrac12 V''(z(t))\,q. \tag{1}
$$
The two transverse Cartesian directions give identical copies of (1).

**Does the set**
$$
          \mathcal S=\{A>0:|\operatorname{tr} M(A)|<2\}
$$
**always have at most $2n-1$ connected components?**

Here and below a band is a connected component of $\mathcal S$. We count only variation in the release amplitude, with all radii and masses fixed. Half a period is the natural interval because the coefficient of (1) repeats when $z$ changes sign. In particular $\operatorname{tr} M=0$ is inside a band, although the full-period matrix then equals $-I$.

\newpage

# Results for review

**Theorem 1.** For every fixed system the stable set consists of finitely many bounded open intervals. It contains the entire interval
$$
               (\alpha r_n,\beta r_1)
$$
whenever the latter is nonempty, and it lies inside $(\alpha r_1,\beta r_n)$. Here $\alpha,\beta$ are the band edges of a single unit ring, with
$$
           1.320<\alpha<1.325,\qquad 4.95<\beta<4.98.
$$
Every system with $r_n/r_1\le(7+2\sqrt{10})/3$ has exactly one band, with simple edges.

**Theorem 2.** Fix $n$ and consider a sequence of systems. For adjacent rings write
$$
 \epsilon_i=\frac{r_i}{r_{i+1}},\qquad
 \delta_i=\frac{m_i}{m_{i+1}},\qquad
 \ell_i=r_{i+1}\frac{\delta_i^{2/3}}{\epsilon_i}.
$$
Suppose for every $1\le i<n$ that
$$
        \frac{\epsilon_i^3}{\delta_i}\to0,\qquad
        \frac{\delta_i^2}{\epsilon_i^3}\to0 . \tag{2}
$$
Then all sufficiently late systems have exactly $2n-1$ bands, with simple edges. There is one near each radius and one between each adjacent pair. Their endpoints are asymptotic, respectively, to
$$
                (\alpha r_i,\beta r_i),
                \qquad (\xi_D\ell_i,\xi_N\ell_i),
$$
where $d=1/\sqrt2$, $L=\pi/2$ and
$$
  \xi_D^3=\frac{3\pi}{64d\coth(dL)},\qquad
  \xi_N^3=\frac{3\pi}{64d\tanh(dL)}.
$$
For example use $r_i=R^{i-1}$, $m_i=r_i^p$, $3/2<p<3$, and take $R$ sufficiently large. The result gives no explicit threshold in $R$.

\newpage

# 1. How to read the stability bands

**A finite example.** Take $(r_1,r_2)=(1,1000)$ and $(m_1,m_2)=(1,10^6)$. At $A=2,40,2000$ the motion is transversely stable. At $A=1,10,100,6000$ it is unstable. Thus at least three bands occur. Section 7 proves these statements by interval enclosures.

![](bands.png){width=100%}

The curves show the direction of a solution vector at the upper turning point, in the coordinates of Section 2. The shaded strip represents strict stability. The stability classification at each marked point in the lower panel is certified. The curves between samples are numerical illustrations. The finite example alone gives no upper bound on the number of bands.

## Relation to the physical motion

The potential is even in $z$ and $V'(z)>0$ for $z>0$. The solution has finite period at every finite $A>0$ since the turning points are simple. The three-dimensional potential is harmonic near the axis. Its two transverse second derivatives coincide by rotational symmetry, so each equals $-V''(z)/2$. The mixed derivatives vanish there. This proves (1).

Within a band the determinant-one matrix $M$ has a nonreal conjugate pair of unit eigenvalues, so all transverse solutions stay bounded. Outside the closed trace range $[-2,2]$ there is an exponentially growing solution. Section 2 deals also with the boundary. We make no assertion of nonlinear stability.

\newpage

# 2. A regular quarter-period equation

Write $z=A\sin\theta$ on the first quarter, $0\le\theta\le L$, with $s=\sin\theta$ and $c=\cos\theta$. Define
$$
 U_i=\sqrt{r_i^2+A^2s^2},\qquad T_i=\sqrt{r_i^2+A^2},
 \qquad B_i=\frac{2m_i}{U_iT_i(U_i+T_i)},\qquad F^2=\sum_i B_i.
$$
Energy conservation and rationalization give
$$
        \dot z^2=2[V(A)-V(z)]=A^2 c^2 F^2,\qquad \dot\theta=F.
$$
All the factors defining $F$ are regular and positive up to the endpoints. Introduce
$$
 J_i=\frac{A^2}{2}\left(\frac1{U_i^2}+\frac1{U_i(U_i+T_i)}\right),
 \qquad J=\frac{\sum_i B_i J_i}{\sum_i B_i}.
$$
The logarithmic derivative of $F$ in $\theta$ is $-scJ$. Set
$$
       w=\sqrt F\,q,\qquad
       K=\tfrac34 s^2 J(2+c^2J).
$$
Then (1) becomes
$$
                   w''=(\tfrac12-K)w, \tag{3}
$$
where primes on $w$ refer to $\theta$.

To check this reduction put $p=\dot z$ in the open quarter. In the variable $z$, $p p_z=-V'$ and $p p_{zz}+p_z^2=-V''$. Substitution into (1) gives
$$
 (\sqrt p\,q)_{zz}+\tfrac34(p_z/p)^2\sqrt p\,q=0 .
$$
Changing from $z$ to $\theta$ gives a first derivative with coefficient $\tan\theta$. On inserting $\sqrt p\,q=\sqrt{A c}\,w$ the coefficient of $w$ on the left becomes
$$
  -\tfrac12-\tfrac34\tan^2\theta+
          \tfrac34(\tan\theta+scJ)^2=K-\tfrac12.
$$
Regularity extends (3) to the closed quarter.

\newpage

## Endpoint test

Let $u,v$ solve (3) with initial data $(1,0),(0,1)$, respectively, and write
$$
       W=\begin{pmatrix}a&b\\ e&f\end{pmatrix}
       =\begin{pmatrix}u(L)&v(L)\\ u'(L)&v'(L)\end{pmatrix},
       \qquad af-be=1.
$$
The change from $(q,\dot q)$ to $(w,w')$ at both endpoints is diagonal with entries $\sqrt F,1/\sqrt F$, since $F'=0$. It commutes with time reversal $R=\operatorname{diag}(1,-1)$. Reflection of the trajectory about the turning point shows that $M$ is similar to $R W^{-1}R W$. Thus
$$
           \operatorname{tr} M=2+4be=4af-2. \tag{4}
$$

**Positivity.** In physical time let $q$ correspond to $v$. It starts at zero with positive derivative. While $q,z$ are positive,
$$
 \frac{d}{dt}(z\dot q-\dot z q)
   =(V'+\tfrac12 z V'')q
   =\sum_i \frac{3m_i r_i^2 z}{2(r_i^2+z^2)^{5/2}}q>0 .
$$
The bracket starts at zero, so $q/z$ increases and cannot return to zero. At the turn $\dot q>0$ as well. This gives $v>0$ on $(0,L]$ and $b,f>0$.

Consequently stability is exactly $a>0$, $e<0$. If $e=0$ or $a=0$ the upper right entry of $R W^{-1} R W$ is $2bf>0$, so the matrix at either edge has a nontrivial Jordan block. One transverse solution is unbounded there.

Finally $(u/v)'=-1/v^2$ on $(0,L]$. Thus $u$ has at most one zero, and $a\le0$ implies $e<0$. Write
$$
                     \phi(A)=\arg(a-ie)\in(-\pi/2,\pi).
$$
This continuous choice always exists by the sign restrictions. Stability is equivalent to $0<\phi(A)<\pi/2$.

\newpage

# 3. A comparison in amplitude

For any smooth parameter $\tau$ in (3), the Wronskian of $u$ with its parameter derivative gives
$$
                \partial_\tau\phi=
        \frac{\int_0^L(\partial_\tau K)u^2\,d\theta}{a^2+e^2}. \tag{5}
$$
In particular two physical systems with pointwise ordered $K$ have ordered angles. Indeed one may interpolate linearly between the potentials. The solution with initial data $(0,1)$ stays positive on $(0,L]$ throughout this interpolation. To see it, compare it with the corresponding solution for the larger potential. The ratio to that positive solution starts at one and has nonnegative derivative while positive, by the Wronskian identity. The same identity at $L$ gives a positive terminal derivative. Hence the branch of $\phi$ used in (5) applies throughout. Strict inequality of the potentials on an open subinterval gives strict angle comparison.

## The one-ring scale

For fixed $\theta$, $J_i$ depends only on $A/r_i$. Dividing $U_i,T_i$ by $A$ shows that $J_i$ is strictly increasing in that ratio, with positive derivative. Thus $K$ for a single ring is strictly increasing in $A$ at every $\theta>0$. As $A/r_i\to0$ it tends uniformly to zero, so $u$ tends to $\cosh(d\theta)$ and $\phi$ starts negative.

The large-ratio sign follows from a useful general observation. Whenever
$$
               \int_0^{L/2} K\,d\theta\longrightarrow\infty, \tag{6}
$$
eventually $a<0$. Otherwise $u$ stays positive on $[0,L)$ and nonnegative at $L$ along a subsequence. Use a function $g$ equal to one through $L/2$, tapering linearly to zero at $3L/4$ and vanishing thereafter. Integration by parts gives
$$
  \int_0^L (g'^2+(d^2-K)g^2)\,d\theta
          =\int_0^{3L/4} u^2((g/u)')^2\,d\theta\ge0.
$$
The boundary term at zero vanishes by $u'(0)=0$. This contradicts (6).

\newpage

For one ring, on $r_i/A\le\theta\le 2r_i/A$ at large $A/r_i$, the factor $J_i$ is bounded below by a positive constant times $(A/r_i)^2$. The quadratic term of $K$ alone implies (6). Thus $\phi$ crosses $0$ and then $\pi/2$, exactly once each and with positive derivative. Call the crossing ratios $\alpha,\beta$. Simplicity here and below means a nonzero derivative of the trace at the edge. This follows from (4), positivity of $b,f$ and a nonzero angle derivative. Section 7 encloses the two constants.

## Confinement and the role of mass

Since $J$ is a positive weighted mean, the angles for the outermost and innermost single rings bound the angle for the mixture, in that order. This gives both inclusions in Theorem 1. It also gives a band somewhere even if the guaranteed inner interval is empty, by continuity between small and large amplitudes. Both endpoint functions $a,e$ are real analytic for $A>0$, by the analytic coefficients of the linear equation on a fixed finite interval. Equivalently, the iterated integral expansion converges locally uniformly in a small complex neighborhood of each positive $A$. Neither endpoint function vanishes identically. Hence only finitely many crossings or contacts are possible in the compact interval $[\alpha r_1,\beta r_n]$.

At fixed amplitude there is a separate ordering in the masses. If $m_i$ is multiplied by $e^{\tau h_i}$, the derivative of $J$ is the covariance of $J_i$ with $h_i$ for weights proportional to $B_i$. When $h_i$ increases with $i$ and is nonconstant this covariance is strictly negative. This follows by averaging $(J_i-J_j)(h_i-h_j)/2$ over two independent choices of indices. The terminal angle then decreases strictly with $\tau$.

For two fixed radii the set of positive mass ratios giving stability at a fixed amplitude is therefore an interval, possibly empty or unbounded. It is nonempty exactly when
$$
                         \alpha r_1<A<\beta r_2,
$$
by the limiting single-ring angles. This result fixes amplitude and varies the masses. The question fixes the masses and varies amplitude.

\newpage

# 4. A radius condition for one band

Define the axial force factor and its negative logarithmic slope by
$$
 h(z)=V'(z)/z=\sum_i\frac{m_i}{(r_i^2+z^2)^{3/2}},\qquad
 E(z)=-z h'(z)/h(z).
$$
Since $F^2=2\int_s^1 t h(At)\,dt/(1-s^2)$, differentiation gives
$$
      1+c^2 J=\frac{h(As)}{F^2}.
$$
For $0<s<1$, the logarithmic derivative of the right side in $A$ equals the average of $E(At)-E(As)$ on $[s,1]$ with weights $t h(At)$. Thus if $E$ increases strictly then $\partial_A J>0$, so (5) gives exactly one band and simple edges.

Use probabilities proportional to $m_i/(r_i^2+z^2)^{3/2}$ and let $X$ take values $z^2/(r_i^2+z^2)$. Then $E=3\mathbb E X$ and
$$
          \frac{z E'(z)}{3}
          =2\mathbb E [X(1-X)]-3\operatorname{Var}(X).
$$
This follows by differentiating both the values and their normalized probabilities.

Let $l\le X\le h_*$ be the extreme values, and $g(x)=\sqrt{x(1-x)}$. For fixed mean, placing the probability on the endpoints increases the variance and decreases $\mathbb E[X(1-X)]$, by convexity of $x^2$. If the endpoints differ, the resulting maximum ratio over all means is
$$
 \frac{\operatorname{Var}(X)}{\mathbb E[X(1-X)]}
 \ \le\
 \left(\frac{h_*-l}{g(l)+g(h_*)}\right)^2
 =\frac{z^2(r_n-r_1)^2}{(z^2+r_1r_n)^2}
 \le\frac{(r_n-r_1)^2}{4r_1r_n}.
$$
For endpoint probabilities $p,1-p$ the first inequality follows by subtracting $p(1-p)(g(l)+g(h_*))^2$ from the denominator $p g(l)^2+(1-p)g(h_*)^2$, leaving a square. If the endpoints coincide the variance vanishes.

\newpage

The last bound is at most $2/3$ precisely for $r_n/r_1\le(7+2\sqrt{10})/3$. Even at equality, $E'(z)>0$ except possibly at $z=\sqrt{r_1 r_n}$. This proves the remaining analytic part of Theorem 1.

The constant is optimal for requiring $E$ increasing for all masses. Above this ratio take just the two extreme radii, set $z=\sqrt{r_1r_n}$ and choose masses giving equal probabilities there. The two endpoint values of $g$ coincide, all bounds are attained and $E'(z)<0$. Small positive masses on intermediate rings preserve this strict failure. This does not establish optimality of a one-band criterion.

# 5. The separated scales

We prove Theorem 2. In the rest of the proof all limits are along the sequence in (2), possibly after passing to a subsequence. The notation $P\lesssim Q$ means $|P|\le C Q$ for a constant uniform along the sequence. Write $P\asymp Q$ for mutual bounds of positive quantities.

Conditions (2) imply $\epsilon_i,\delta_i\to0$. Also
$$
          \ell_i/r_i=(\delta_i/\epsilon_i^3)^{2/3}\to\infty,
 \qquad \ell_i/r_{i+1}=(\delta_i^2/\epsilon_i^3)^{1/3}\to0.
$$
The $2n-1$ scales $r_1,\ell_1,r_2,\ldots,r_n$ are strictly separated. The same two conditions hold for the radius and mass ratios of any inner and outer rings by multiplying along the chain.

The equation (3) is invariant under choosing the length and mass of any ring as units. We shall repeatedly select a reference ring and set its radius and mass to one. In these units the following three observations hold.

1. Each larger ring has $B_j\le m_j/r_j^3=o(1)$ for bounded $A$, and $J_j\lesssim A^2/r_j^2$.
2. For the reference ring $B$ stays bounded above and below by positive constants for bounded $A$. It tends uniformly to one as $A\to0$, while its $J$ contribution is $O(A^2)$.
3. Every smaller ring has $m_j/r_j\to0$ and $m_j^2/r_j^3\to0$.

\newpage

## Estimates for inner rings

For an inner ring put $P_j=B_j J_j$. Directly from the positive formulas of Section 2,
$$
 B_j\le \frac{2m_j}{A^2r_j},\qquad
 P_j\le\frac{2m_j}{(r_j^2+A^2s^2)^{3/2}},\qquad
 \int_0^L s^2 P_j^2\,d\theta\lesssim\frac{m_j^2}{A^3 r_j^3}. \tag{7}
$$
The last estimate follows from $2\theta/\pi\le s\le\theta$ and the substitution $A\theta/r_j=y$. The majorant is a constant times $y^2/(1+y^2)^3$, which is integrable on the half-line.

In our convergence arguments we use the parameter derivative $\partial=A\partial_A$ at fixed system. The absolute derivatives of $B_j,J_j,P_j$ are bounded by constants times the same positive expressions. Indeed the logarithmic derivatives of $U_j,T_j$ lie in $[0,1]$, and positive sums average logarithmic derivatives. The same reasoning gives $|\partial K|\lesssim K$. All estimates on negligibly small terms below therefore hold also for their first parameter derivatives, by the product rule on the indicated positive terms.

## At a ring

For $A$ in a compact subinterval of $(0,\infty)$ in reference units, (7) implies that the inner rings contribute $o(1)$ uniformly to $\sum B_j$ and $o(1)$ in $L^2(0,L)$ to $s\sum P_j$. The outer terms tend to zero uniformly. Thus $sJ$ converges in $L^2$ to its reference-ring value, together with its parameter derivative. The denominator is bounded away from zero. Products converge in $L^1$ by Cauchy–Schwarz, so $K$ and $\partial K$ converge in $L^1$ to their single-ring counterparts, uniformly in this amplitude range.

The first-order system for $(u,u')$ then gives uniform convergence of the endpoint data and their parameter derivatives to those for one ring. Indeed include $(\partial u,\partial u')$ as two additional unknowns, with the differentiated equation forced by $-(\partial K)u$. The joint linear systems have bounded integrated coefficient norm, and the integral equation and Gronwall inequality bound solution differences by a constant times the $L^1$ coefficient difference.

\newpage

## Between two rings

Use the larger ring as reference. Write $\epsilon,\delta$ for the radius and mass of the adjacent inner ring, with label $i$, and
$$
                   \ell=\delta^{2/3}/\epsilon .
$$
Take $A=\xi\ell$, with $\xi$ ranging over any compact subinterval of $(0,\infty)$. In this regime $A\to0$, $\epsilon/A\to0$, and
$$
      \frac{\delta}{A^2\epsilon}
           =\xi^{-2}\frac{\epsilon}{\delta^{1/3}}\longrightarrow 0 .
$$
By (7), $B_i=o(1)$ uniformly. Even smaller rings have $m_j/r_j=o(\delta/\epsilon)$ and $m_j^2/r_j^3=o(\delta^2/\epsilon^3)$. Thus the denominator of $J$ tends uniformly to one and its parameter derivative tends to zero. Also
$$
         \|sP_i\|_2=O(1),\qquad \|sJ-sP_i\|_2=o(1),
$$
with corresponding derivative bounds. These statements use (7) for inner rings and $J_j=O(A^2)$ for the reference and outer rings.

The term $sP_i$ tends uniformly to zero away from $\theta=0$ since $\delta/A^3=O(\epsilon^3/\delta)=o(1)$. Its bounded $L^2$ norm therefore implies a vanishing $L^1$ norm, by splitting off a short interval at zero. Consequently only the square in $K$ contributes at leading order,
$$
        \left\| K-\tfrac34 c^2s^2 P_i^2\right\|_1=o(1), \tag{8}
$$
and the derivative of this difference also tends to zero in $L^1$.

Put $\theta=(\epsilon/\ell)y$ with $y$ fixed. Then
$$
 \frac{U_i}{\epsilon}\to\sqrt{1+\xi^2y^2},\qquad
 \frac{T_i}{A}\to1,\qquad
 \frac{\epsilon^3 P_i}{\delta}\to(1+\xi^2y^2)^{-3/2}.
$$
For the last limit use $P_i=\delta A^2(1+U_i/(U_i+T_i))/(U_i^3 T_i(U_i+T_i))$. Each limit holds also after differentiation with respect to $\log\xi$, since the rescaled positive denominators have nonzero limits and $\epsilon/\ell$ is independent of $\xi$.

\newpage

The density in (8), multiplied by $d\theta/dy$, tends to
$$
                  \frac{3}{4}\frac{y^2}{(1+\xi^2y^2)^3}
$$
because $\ell^3=\delta^2/\epsilon^3$. Extend the rescaled density by zero beyond $y=L\ell/\epsilon$. The same integrable majorant as in (7) works for the density and its derivative, uniformly in the specified range of $\xi$. Dominated convergence, uniform on this range by the uniform pointwise limits, gives
$$
 \begin{aligned}
 \int_0^L K\,d\theta&\to \lambda(\xi)=\frac{3\pi}{64\xi^3},&
 \int_0^L \partial K\,d\theta&\to-3\lambda(\xi),\\
 \int_0^L\theta(K+|\partial K|)\,d\theta&\to0 .
 \end{aligned} \tag{9}
$$
The integral constant uses $\int_0^\infty y^2(1+y^2)^{-3}dy=\pi/16$, by $y=\tan t$. The last limit follows by concentration at zero and the bounded total integrals.

## The limiting endpoint data

The first-order system used above now gives bounded solutions and bounded first parameter derivatives, since $\|K\|_1+\|\partial K\|_1$ stays bounded. Thus $u(t)=1+O(t)$ and $\partial u(t)=O(t)$ uniformly. Variation of constants gives
$$
 \binom{a}{e}=
 \binom{\cosh(dL)}{d\sinh(dL)}
 -
 \int_0^L\binom{\sinh(d(L-t))/d}{\cosh(d(L-t))}K(t)u(t)\,dt.
$$
By (9) the limit is
$$
 \binom{a_\infty}{e_\infty}=
 \binom{\cosh(dL)-\lambda(\xi)\sinh(dL)/d}
       {d\sinh(dL)-\lambda(\xi)\cosh(dL)}. \tag{10}
$$
Indeed replacing the smooth kernel by its value at zero and $u$ by one costs $O(\int tK(t)\,dt)$. Differentiating the same formula costs $O(\int t(K+|\partial K|)\,dt)$ in these replacements. This proves convergence with one derivative, uniformly on compact positive ranges of $\xi$.

\newpage

# 6. Counting all the bands in the limit

The signs in (10) give $a_\infty>0,\ e_\infty<0$ precisely on $\xi_D<\xi<\xi_N$. The first coordinate increases through zero at $\xi_D$, the second at $\xi_N$. Both zeros are simple. Thus on any fixed compact range of $\xi$ containing both edges in its interior there is eventually just one band, with simple edges converging in this scale to those in Theorem 2. Uniform convergence of the derivatives ensures uniqueness of the zero near each edge. The uniform value convergence fixes the signs away from small edge neighborhoods. At each ring scale the same argument applies with the two single-ring edges from Section 3.

It remains to exclude additional bands between the scales. Consider any sequence of amplitudes between neighboring ring scales in the units of Section 5, so that
$$
                 A/\epsilon\to\infty,\qquad A\to0.
$$
We need the two cases escaping compact subintervals in $\xi=A/\ell$.

## Above the intermediate scale

If $A/\ell\to\infty$, the right side of the last estimate in (7) for the adjacent inner ring is $(\ell/A)^3=o(1)$ up to a constant. For all smaller rings the bound is smaller still. The denominator of $J$ has a uniform positive lower bound from the reference ring. Hence $\|sJ\|_2\to0$ and $K\to0$ in $L^1$. The limits of $a,e$ are $\cosh(dL),d\sinh(dL)$, both positive, which excludes stability.

## Below the intermediate scale

If $A/\ell\to0$, restrict attention to
$$
        \epsilon/A\le\theta\le 2\epsilon/A,\qquad
        D=\delta/(\epsilon A^2).
$$
On this short interval $s\asymp\epsilon/A$, $c\to1$, $U_i\asymp\epsilon$, $T_i\asymp A$. Therefore $B_i\asymp D$ and $J_i\asymp(A/\epsilon)^2$. The sum of all $B_j$ is $O(1+D)$ by (7) and the outer estimates. The positivity of all terms gives
$$
             J\gtrsim(A/\epsilon)^2\frac{D}{1+D}.
$$

\newpage

Using only the quadratic term of $K$, we find
$$
 \int_0^{L/2} K\,d\theta
 \gtrsim \frac{A}{\epsilon}\left(\frac{D}{1+D}\right)^2
 \gtrsim \min\left\{\frac A\epsilon,\left(\frac{\ell}{A}\right)^3\right\}
 \longrightarrow\infty.
$$
Thus $a<0$ eventually by (6), again excluding stability.

## Exhaustion

Take a fixed closed interval of positive scale factors at each of the $2n-1$ scales, with the corresponding two limiting edges in its interior. These amplitude intervals are eventually disjoint. We have shown that each contains one band strictly inside, with its endpoints asymptotic to the stated values.

Suppose additional stable amplitudes occur outside these intervals along a subsequence. Divide the chosen amplitude by each scale and extract a further subsequence on which each quotient has a limit in $[0,\infty]$. If any limit is positive and finite, it must be outside the interior of the corresponding chosen interval. The limiting endpoint data at that ratio have a strict sign excluding stability, a contradiction.

Otherwise every limit is zero or infinity. The extremes below all scales or above them are excluded by the single-ring bounds in Theorem 1. In every remaining case the amplitudes lie between neighboring ring scales and satisfy exactly one of the two escape conditions above. Both lead to a contradiction. This completes the proof of Theorem 2.

## What remains open

The separated systems give the proposed maximum for arbitrarily many rings. In the proof of Theorem 1, however, the pointwise monotonicity in amplitude can fail when the radius ratio is large. The comparison in the masses at a fixed amplitude gives no count of the folds of a boundary as amplitude varies. In particular, we have no proof that arbitrary two-ring systems have at most three bands.

\newpage

# 7. Certified finite calculations

In the tables each pair records the strict signs of $(a,e)$. The sign pair $(+,-)$ is stable, $(+,+)$ gives trace above $2$, and $(-,-)$ gives trace below $-2$, by (4).

For a unit ring both endpoint magnitudes exceed $0.001$ at every tabulated amplitude.
$$
\begin{array}{c|cccc}
 A&1.320&1.325&4.95&4.98\\ \hline
 (a,e)&(+,+)&(+,-)&(+,-)&(-,-)
\end{array}
$$
Together with the uniqueness in Section 3 these comparisons give the bounds for $\alpha,\beta$ in Theorem 1.

For $r=(1,1000)$, $m=(1,10^6)$ both magnitudes exceed $0.2$ at the following samples.
$$
\begin{array}{c|ccccccc}
 A&1&2&10&40&100&2000&6000\\ \hline
 (a,e)&(+,+)&(+,-)&(-,-)&(+,-)&(+,+)&(+,-)&(-,-)
\end{array}
$$
Thus three distinct components are necessary. This implication uses only the classifications at these amplitudes.

## Interval propagation

The program **verify.py** uses ball arithmetic to integrate (3) at the tabulated inputs. Set $\theta_j=L(j/N)^2$, $0\le j\le N$, with $N=32768$ for the first table and $4096$ for the second. On a single step of length $h$ use a ball $I$ containing $d^2-K$ throughout the step, from the explicit formulas in Section 2 evaluated on the hull of the two mesh points. Require $Q=h^2\sup_{y\in I}|y|<1$.

In local coordinates the equation from initial data $x,y$ is
$$
   u(t)=x+yt+\int_0^t (t-v)G(v)u(v)\,dv,\qquad G(v)\in I.
$$
Let $E$ denote the interval centered at zero of radius $Q^2/(1-Q)$. The two diagonal entries of the transfer matrix each belong to $C$, and the upper and lower off-diagonal entries belong to $S,D$, respectively, where
$$
 \begin{aligned}
 C&=1+I h^2/2+E/24,\\
 S&=h+I h^3/6+hE/120,\\
 D&=I h+E/(6h).
 \end{aligned}
$$

\newpage

The first integral in each column gives the terms linear in $I$, since the kernels are nonnegative. For $k\ge2$ the absolute bounds on the terms obtained with $k$ integrations against the kernel are
$$
       \frac{Q^k}{(2k)!},\qquad
       \frac{hQ^k}{(2k+1)!},\qquad
       \frac{Q^k}{h(2k-1)!}
$$
for the diagonal, upper and lower entries. These follow by integrating powers of $t$ and differentiating the outer integral for the lower row. Summing with denominators replaced by their values at $k=2$ gives the stated intervals. The diagonal entries need not coincide. The interval operations enclose them independently. The program checks both strict signs and lower bounds on magnitudes and reports outward bounds in millionths.

## Independent checks

The program **audit.py** evolves the original axial and transverse equations in scaled physical time. It stops at the first upper turning point and computes the trace from the two transverse solutions. At the eleven samples the endpoint data agree with the ball enclosures. The program **identity.py** checks (3) directly from $\dot\theta=F$, and other algebraic steps. A separate integration in **limit.py** tests the intermediate scale for four rings using $\log\tan\theta$ as independent variable. Numerical checks between certified samples give no additional rigorous bounds.

# 8. Physical sources and scope

R. A. Broucke and A. Elipe, [The dynamics of orbits in a potential field of a solid circular ring](https://rcd.ics.org.ru/RD2005v010n02ABEH000307/), *Regular and Chaotic Dynamics* **10** (2005), 129–143, discuss the axial oscillations as Family 1. See also their discussion of the stability index near Table 1.

T. Bountis and K. E. Papadakis, [The stability of vertical motion in the N-body circular Sitnikov problem](https://doi.org/10.1007/s10569-009-9194-5), report a single stability interval for a uniform ring. We consulted the journal abstract. We give a direct proof here as the starting point for several rings.

V. V. Sidorenko, [On the circular Sitnikov problem: the alternation of stability and instability in the family of vertical motions](https://arxiv.org/abs/1102.3315v1), Section 7, relates a ring to at least three equal primaries on a regular polygon. His equation (33) gives the one-ring transverse equation in a fixed frame with a particular radius and mass normalization. The two-primary problem in the earlier sections has different transverse dynamics.

Here each wire is an imposed, independent source of gravity. We allow different radii in the same plane. We do not require moving point masses on several polygons to form a central configuration. We count stability using the trace over half an axial period throughout, so a full-period trace plot cannot be used with the same strict cutoffs.
