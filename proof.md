# How long can a barely overloaded fiber bundle last?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

## The experiment

Load $n$ parallel brittle fibers by a constant total force shared equally by all survivors. Thresholds are independent uniform variables on $(0,1)$, written in descending order $U_1>\cdots>U_n$. Find the largest force sustainable by this sample,
$$
 C=\max_{1\le k\le n} kU_k.
$$
Start again with **all** fibers, just above this force. Take the right limit for each finite sample. Thus
$$
 K_0=n,\qquad K_{i+1}=f(K_i),\qquad
 f(k)=\#\{j:U_j>C/k\},\qquad
 T_n=\min\{i:K_i=0\}.
$$
Each update removes all failures simultaneously. Since $f(k)<k$, the count of updates includes the final step and is at most $n$.

**Question.** For every deterministic sequence $b_n$ with $n^{1/3}\ll b_n\ll n$ (both ratios tend to zero), is it true that
$$
 \lim_{n\to\infty}\frac{\sqrt n}{b_n^{3/2}}
       \log\Pr(T_n>b_n)=-\frac{2\sqrt2}{3}\ ? \tag{1}
$$
Logarithms are natural. A fixed overload above the thermodynamic strength would give a different experiment. Here the load tracks each sample's own strength.

\newpage

# Results for review

Let $B$ be two-sided standard Brownian motion with independent halves and $B(0)=0$. Put
$$
 Z(x)=B(x)-2x^2,\quad M=\max_{\mathbb R} Z,\quad X=\arg\max_{\mathbb R} Z,
 \quad I=\int_{\mathbb R}\frac{dx}{M-Z(x)}.
$$
Let $S_n$ count the updates before first reaching the maximizing rank of $kU_k$. This is the number of strict decreases in survivor count in the **left** limit of the experiment. Indeed if $h$ is the unique maximizing rank then $f(k)\ge h$ for $k>h$, and in the left limit only the update at $h$ changes. There it retains $h$ fibers. Ties of maximizing ranks have probability zero.

**Theorem A.** Jointly in distribution and with convergence of each mean,
$$
 (S_n,T_n)/n^{1/3}\ \Longrightarrow\
 \left(\int_X^\infty\frac{dx}{M-Z(x)}, I\right).
$$
In particular $0<\mathbb E I<\infty$ and $\mathbb E T_n/\mathbb E S_n\to2$ by reflection.

**Theorem B.** The limiting lifetime satisfies
$$
 \lim_{t\to\infty} t^{-3/2}\log\Pr(I>t)=-2\sqrt2/3.
$$
This gives a sequential limit at continuity points of the law. Even a perfect fit to this limiting law at fixed scaled times would leave (1) open. Its probabilities can be exponentially small on increasing scales. The finite sample calculation below gives an independent check including the endpoint $T_n=n$.

\newpage

# The sample strength landscape

Write $r=n^{1/3}$, $m=r^2$, $k_0=\lfloor(n+1)/2\rfloor$ and $x_k=(k-k_0)/m$. Using independent mean-one exponentials $E_0,\ldots,E_n$, set
$$
 H_k=\sum_{i=k}^n E_i,\qquad F_k=kH_k,\qquad
 g_k=(\max_j F_j-F_k)/n.
$$
Normalized exponential spacings give $U_k=H_k/H_0$ in law, since the spacings are uniform on their simplex. The common normalization cancels from $f$.

On compact sets, interpolating at the points $x_k$, we have
$$
 Z_n(x_k)=2(F_k-F_{k_0})/r^4\ \Longrightarrow\ Z
                                                        \tag{2}
$$
in the uniform topology. The mean parabola $k(n+1-k)$ gives $-2x^2$ in this scaling. In the centered part, the term $(k-k_0)(H_k-\mathbb E H_k)$ is uniformly $O_P(m\sqrt n)$ by the maximal inequality for partial sums. The other term is $k_0$ times a centered sum over the indices between $k$ and $k_0$, with a sign depending on the side. Donsker's theorem gives independent Brownian halves with coefficient $2k_0\sqrt m/r^4\to1$.

We use a high probability event $G$ on which
$$
 \max_k |H_k-\mathbb E H_k|\le m,\quad
 \tfrac12 d-D\log n\le\sum_{i\in J}E_i\le 2d+D\log n
                                                        \tag{3}
$$
for all consecutive blocks $J$ of length $d$. Its complement has probability $O(n^{-10})$ for large fixed $D$. Indeed the first failure has bound $O(n e^{-c r})$ and the others follow by exponential moments at fixed small parameters and a union bound. Throughout the proof $c$ and $D$ or $A$ in estimates denote positive constants that may change.

## Localization

For integer $s\ge0$ call $s\le |x_k|<s+1$ shell $s$. For large enough $s$, on $G$, the condition $g_k\le c_0 s^2r$ for sufficiently small fixed $c_0$ forces
$$
 -\operatorname{sgn}(k-k_0)(V_a-a)\ge c a^2/n,\qquad a=|k-k_0|, \tag{4}
$$
where $V_a$ sums the $a$ exponentials between the ranks, including the smaller index and excluding the larger. Indeed the mean difference $F_k-F_{k_0}$ is $-a^2+O(a)$ and the first centered term in (2) is bounded by $am$. The other centered term must supply the deficit, as $F_k-F_{k_0}\ge-ng_k$.

On either side, a maximum of these signed partial sums over $a\le (s+1)m$ exceeding $cs^2r$ has probability at most $A e^{-c s^3}$, by the exponential martingale maximal inequality at parameter a small constant times $s/r$. Here and below we use $\log\mathbb E e^{\theta(E_i-1)}\le A\theta^2$ for $|\theta|\le1/2$. This bounds the probability of any such small gap in each distant shell on $G$.

Thus the maximizing rank is tight in $x$ coordinates. The Brownian maximum is attained since $B(x)=o(x^2)$ almost surely at both ends. It is unique almost surely. On any fixed compact interval the maximum after adding a linear term $p x$ is convex in $p$ and has one-sided derivatives given by the extreme maximizing coordinates. Differentiability for almost every $p$, Fubini and equivalence under a deterministic linear Brownian drift imply uniqueness at $p=0$. Use an increasing sequence of compact intervals. Consequently (2) holds jointly with convergence of the maximum and maximizing coordinate. On compacts $2g_k/r=\max Z_n-Z_n(x_k)$ converges in law to $M-Z$.


# Counting ranks close to the maximum

We need an estimate uniform down to a gap of order one. The following walk bound also handles the drift created by conditioning on an atypically high rank.

## A one-sided estimate

For $L\ge1$ let a walk start at zero with independent identically distributed increments of the form $\pm(E-1)-\delta$, where $E$ is exponential of rate in $[1/2,2]$, the sign is fixed, and $|\delta|$ is bounded by a fixed constant. Suppose the absolute mean $|\mu|$ of an increment is at most $D/\sqrt L$. For $u\ge0$,
$$
 \Pr(\max_{1\le j\le L} W_j\le u)\le A_D (1+u)/\sqrt L. \tag{5}
$$
To see this, exit $(-b,u)$ with $b=\eta\sqrt L$, $\eta$ a sufficiently small positive constant depending on $D$. Take the first test at time one and allow the starting point $u=0$. We may assume $b\ge1$ and $u\le b$ by increasing the bound. The exit time $\tau$ has finite mean by a geometric bound using a single sufficiently large jump. Overshoots have uniformly bounded first two conditional moments by memorylessness in the unbounded direction and bounded increments in the other.

Let $p$ be the probability of lower exit. Before exit the expected increase in $W^2$ per step is at least $1/4-2b|\mu|\ge1/8$. Stopping (first at bounded times, then using the overshoot bounds) gives
$$
 \mathbb E\tau\le A((1+u)^2+b^2p),\qquad
 bp\le u+A+|\mu|\mathbb E\tau
$$
from the second and first moments. Choose $\eta$ small enough to absorb the resulting $A|\mu|b^2p$ into the left side. Then $p+\mathbb E\tau/L\le A_D(1+u)/\sqrt L$, which proves (5).

## Two independent constraints

For $0\le u\le r$ we claim
$$
 \mathbb E\big[{\bf1}_G\#\{k\text{ in shell }s:g_k\le u\}\big]
       \le A(1+u)^2(1+s)^2 e^{-c s^3}. \tag{6}
$$
On $G$ all such ranks lie within $[n/8,7n/8]$ for large $n$ by the mean parabola and (3). Use
$$
 L=\lfloor m/(16(1+s)^2)\rfloor .
$$
For $1\le j\le L$ let $V_j^+$ sum $E_k,\ldots,E_{k+j-1}$, and $V_j^-$ sum $E_{k-j},\ldots,E_{k-1}$. Both $F_{k\pm j}-F_k\le nu$ are necessary. Expanding them gives
$$
 jH_k-(k+j)V_j^+\le nu,\qquad
 -jH_k+(k-j)V_j^-\le nu.
$$
Using (3) and $|n+1-2k|\le 2(s+1)m+1$ gives the deterministic restrictions
$$
 j-V_j^+\le A(u+(1+s)j/r),\qquad
 V_j^--j\le A(u+(1+s)j/r).
$$
Now drop $G$ after imposing the restrictions. They use disjoint exponentials, and the slopes are $O(1/\sqrt L)$ when $L\ge1$. By (5) the joint probability is at most $A(1+u)^2(1+s)^2/m$, also true trivially when $L=0$.

For all sufficiently large $s$ we can include (4) at the cost of an extra $A e^{-c s^3}$ in this bound. Tilt the $a$ variables in (4) by the exponential of $\theta$ times the signed centered sum there, with $\theta=\alpha a/n$ and $\alpha>0$ a small constant. On (4) the original density relative to the new one is bounded by
$$
 \exp(-c\theta a^2/n+A a\theta^2)\le e^{-c' s^3}.
$$
The entire window toward the center is tilted, the opposite one is untouched. The rates remain in $[1/2,2]$, with changes $O((1+s)/r)$. Both applications of (5) therefore still hold. Summation over the $O(m)$ ranks proves (6).


# From ranks to redistribution rounds

Let $d=k-f(k)$ for a visited positive rank $k$. For $d<k$,
$$
 H_{k-d+1}-H_k\le ng_k/k < H_{k-d}-H_k. \tag{7}
$$
The first inequality also holds for $d=k$. On $G$, for starting ranks in $[n/8,7n/8]$, (3) gives
$$
 d\le A(g_k+\log n),\qquad g_k\le A(d+\log n).
$$
For the second inequality when $d=k$ use $g_k=O(n)$. Outside the middle interval $g_k\ge cn$ on $G$. For $k<n/8$ all remaining fibers fail in one round since $\max F_j>kH_1$ there. For $k>7n/8$ a round removes at least $cn$ fibers by (7) or ends the process. These extremes cost only $O(1)$ rounds.

Each round in the middle with $d<\log n$ starts at a distinct rank with $g_k\le A\log n$. The expected number on $G$ is $O(\log^2 n)$ by (6). A longer round uses the disjoint block $k-d<j\le k$. Throughout this block,
$$
 g_j\le g_k+dH_k/n\le A d,\qquad
 1\le A\sum_{k-d<j\le k}(1+g_j)^{-1}. \tag{8}
$$
For $1\le v\le r$, (6) in dyadic intervals up to $v$ yields
$$
 \mathbb E\left[{\bf1}_G
 \sum_{j\text{ in shell }s,\ g_j\le v}(1+g_j)^{-1}\right]
 \le A v (1+s)^2 e^{-c s^3}.
$$
Indeed the range $g_j\le1$ costs a constant times the shell factor, and doubling the cutoff from $w$ to $2w$ costs at most $A w$ times that factor, truncating at $v$.

For rounds starting with $g_k\le\epsilon r$, (8) needs only $v=A(\epsilon r+\log n)$ by the step bound. Thus the limsup of the expected number of such rounds divided by $r$ is $O(\epsilon)$ for sufficiently small fixed $\epsilon$.

For distant shells the remaining sum with $g_j>r$ has expectation on $G$ at most
$$
 A r(s^{-2}+ e^{-c s^3}).
$$
Indeed $g_j\ge c_0 s^2 r$ gives the first bound directly, and (4) gives the second for the exceptional ranks. In counting rounds starting with $|x_k|>R$, $R$ a large integer, at most one of their blocks can intersect the central interval $|x_j|\le R$ since the updates decrease. Charge that round separately. Summing now bounds the limsup of the expected number of these rounds divided by $r$ by $O(1/R)$. In both truncations the cost on $G^c$ is negligible since $T_n\le n$.

## Passage to the integral

On any fixed enlarged compact window in $x$, uniformly in starting ranks,
$$
                  d/r=2g_k/r+o_P(1).
$$
In fact $g_k=O_P(r)$ there, hence $d=O_P(r)$ by (3). All interval sums of length at most $Ar$ differ from their lengths by $o_P(r)$ uniformly for any fixed $A$, by exponential moments and a union bound. Use (7) and $n/k=2+o(1)$.

Weight each round by $\phi(x_k,2g_k/r)$, continuous, between zero and one, supported in a bounded $x$ interval and zero at gaps below some fixed positive cutoff. For a nonzero weight the contribution after division by $r$ equals
$$
          \frac d m\,\frac{\phi(x_k,2g_k/r)}{d/r}.
$$
This is a Riemann sum over the descending visits. A jump starting beyond the enlarged right edge cannot skip any of the support with high probability, by monotonicity of $f$ and the step estimate at that edge. Inside the enlarged interval the maximum mesh is $O_P(1/r)$. Thus (2) and the joint maximum convergence give the integral of $\phi(x,M-Z(x))/(M-Z(x))$, using zero at gap zero. For $S_n$ keep only starting ranks strictly above the maximizer. This inserts $x>X$ in the limit. These conclusions also follow by realizing the compact process convergence and step errors jointly almost surely along subsequences and using ordinary Riemann convergence.


The weighted sums converge in mean as well, in the sense of convergence of expectations. On $G$ each counted round has $d\ge c_\phi r$ for large $n$, so their normalized sum is bounded by a constant depending only on the cutoffs. On $G^c$ use $n/r$. Choose cutoffs increasing to one away from gap zero, with weight one on $|x|\le R$ and gaps $2g_k/r\ge2\epsilon$ there. The two discarded contributions have vanishing scaled expectation as $R\to\infty$ and $\epsilon\downarrow0$. A single fixed pair of cutoffs already gives a uniform bound on $\mathbb E T_n/r$. Monotone convergence (the maximizing point has zero length) and the truncation estimates give Theorem A.

# The limiting tail

A long lifetime requires small positive gaps over an extended interval. We first bound a Brownian exponential integral on a finite window. We retain the starting height as a variable, which removes the pin at the origin. This step must account for the singularity at the actual maximum.

## Free initial height

On $[-L,L]$ set $Y_x=a-B(x)+2x^2$. Integrating path expectations against $da$ over $\mathbb R$ gives precisely the law of
$$
                     dY_x=dW_x+4x\,dx
$$
with initial Lebesgue measure at $-L$. Indeed for each path one can translate $a$ to $Y_{-L}$ with unit Jacobian. The unpinned increments of $-B$ over ordered disjoint intervals have the independent normal laws of forward Brownian increments. The outside increments directed away from the window are independent of this window.

Work on paths confined to $0<Y<U$ throughout, killing at either boundary. Write $J=\int_{-L}^L Y_x^{-1}dx$. In the next estimates $\lambda\to\infty$, $L=A\lambda$ and $U=D\lambda^2$ for fixed positive $A,D$. We show that the expectation, including integration over the starting point, satisfies
$$
 \mathbb E_{\rm Leb}\left[{\bf1}_{\rm confined}
          e^{\lambda J}\lambda\int_{-L}^L Y_x^{-2}dx\right]
 \le \exp\{(1/6+o(1))\lambda^3\}. \tag{9}
$$

## Energy estimate with one insertion

First bound the potential by using $V(y)=\min(\lambda/y,K)$ with finite $K$. Let $p$ be the forward density from initial density one and $q$ the backward expectation with terminal value one, both with killing and path weight given by the exponential of the integral of $V$. Their equations in increasing forward and backward time respectively have operators
$$
 \tfrac12\partial_y^2-4x\partial_y+V,
 \qquad \tfrac12\partial_y^2+4x\partial_y+V.
$$
The density integrated with $Y_x^{-2}$ inserted at $x$ is $\int_0^U p(x,y)q(x,y)y^{-2}dy$ by the Markov property, first truncating the insertion if needed.

Take a smooth bounded $\phi$ on the half-line with $\phi(0)=0$, $\phi'=1$ on $[0,1]$, $\phi'=0$ above 2, $0\le\phi'\le1$. Form $p_*=e^{-4x\phi}p$, $q_*=e^{4x\phi}q$. In their respective time directions the two transformed operators have identical real quadratic form at a Dirichlet function $v$,
$$
 -\tfrac12\|v'\|_2^2+
 \int_0^U\left[V-8x^2(2\phi'-(\phi')^2)-4\phi\right]v^2\,dy . \tag{10}
$$
For example the forward first derivative coefficient is $4x(\phi'-1)$, and its integral against $vv'$ cancels the term $2x\phi''v^2$. The signs of both terms reverse in the backward equation.

For $0<\eta<1/2$ we bound (10) by
$$
 D_\eta(x)\|v\|_2^2-\tfrac\eta2\|v'\|_2^2,\qquad
 D_\eta(x)=\left(\frac{\lambda^2}{2(1-\eta)}-8x^2\right)_+
                         +2\lambda+C_1 . \tag{11}
$$
Indeed split $v$ with two smooth cutoffs whose squares sum to one, the first supported on $y\le1$, the second on $y\ge1/2$. This adds at most a constant times $\|v\|_2^2$ to the upper bound by the derivative product rule. On the second part $V\le2\lambda$. On the first use
$$
 -\frac{1-\eta}{2}\|w'\|_2^2+\int\frac{\lambda}{y}w^2dy
        \le\frac{\lambda^2}{2(1-\eta)}\|w\|_2^2 .
$$
This follows by expanding the nonnegative integral of $(w'-(1/y-\lambda/(1-\eta))w)^2$ for smooth compact support and passing by density.

Normalize $p_*$ further by $\exp(-\int_{-L}^x D_\eta)$ and $q_*$ by $\exp(-\int_x^L D_\eta)$, writing the normalized functions as $P,Q$. Applying (11) to the derivatives of the squared norms gives
$$
 \eta\int_{-L}^L\big(\|P'\|_2^2+\|Q'\|_2^2\big)dx
       \le 2U e^{8L\|\phi\|_\infty},
$$
where primes here denote spatial derivatives in $y$. These ordinary heat equation estimates hold for the constant initial and final data by $L^2$ approximation with smooth Dirichlet data. For bounded potential the killed heat representation follows from Feynman–Kac.

The two changes of weight by $\phi$ cancel in the product. Apply the Dirichlet inequality $\|v/y\|_2\le2\|v'\|_2$ (integration by parts and Cauchy–Schwarz) to both factors. Thus the left side of (9), with the truncated exponential weight, is at most
$$
 4\lambda\exp\left(\int_{-L}^L D_\eta(x)dx\right)
                    \int_{-L}^L\|P'\|_2\|Q'\|_2\,dx .
$$
The last integral costs at most $U e^{8L\|\phi\|_\infty}/\eta$. Now let $K\to\infty$ by monotone convergence. The integral over the whole line of the positive part in (11) equals $\lambda^3/(6(1-\eta)^{3/2})$. Taking $\eta=\lambda^{-1/2}$ proves (9).


\newpage
# Upper tail bound

Take $L=A\lambda$ with $A$ large. With probability at least $1-C e^{-c A^3\lambda^3}$,
$$
 |B(x)|\le L^2\quad(|x|\le L),\qquad
 |B(x)|\le x^2\quad(|x|\ge L).
$$
Use the Brownian reflection principle in the central interval and on each dyadic enlargement for the exterior. On this event the maximum is inside, $0\le M\le L^2$, and the part of $I$ outside is at most $2/L$.

Write $J(a)$ for the integral in the window with $Y=a-Z$. For $M<a\le M+1$ the path is confined with $U=5L^2$ for large $L$. Since $J(M+1)\le2L$, integrating the derivative in $a$ gives
$$
 e^{\lambda J(M)}\le e^{2L\lambda}
   +\int_M^{M+1}e^{\lambda J(a)}\,\lambda
       \left(\int_{-L}^L\frac{dx}{(a-Z(x))^2}\right)da.
$$
The endpoint uses a monotone limit from above. Restrict the expectation on the left to the good event. For the integral on the right enlarge to all confined pairs of paths and heights. The free initial height identity and (9) apply. Thus
$$
 \Pr(I>t)\le C e^{-c A^3\lambda^3}
       +\exp\{-\lambda(t-2/L)+(1/6+o(1))\lambda^3\}.
$$
Choosing $\lambda=\sqrt{2t}$ and $A$ sufficiently large gives the upper bound in Theorem B. We have used a probability estimate for the discarded paths, with no exponential integrability assumption on them.


# Matching lower bound

Use instead $L=\lambda/4$, $U=1$. Integrate over $a$ and the Brownian law with confinement on the window and require $Y>0$ everywhere outside. Call this finite measure $\rho_\lambda$. It projects to at most the original path probability since $0<a=Y_0<1$. On this event $M\le a$ and $I\ge J$. Given the window, each exterior survival probability is at least $w(y)=1-e^{-2\lambda y}$ at the corresponding endpoint $y$, by comparison with constant outward drift $\lambda$ and the Brownian hitting formula. The two exterior factors are conditionally independent.

For fixed $s>0$ we claim
$$
 \log\int e^{s\lambda J}d\rho_\lambda
       =\lambda^3(s^2/4-1/12)+o(\lambda^3). \tag{12}
$$
For driftless Brownian motion killed on $(0,1)$ the change of measure to drift $4x$ has log density
$$
 4L(Y_L+Y_{-L})-4\int_{-L}^L Y_x\,dx-\int_{-L}^L 8x^2dx
              =-\lambda^3/12+O(\lambda)
$$
uniformly on confined paths. This follows by integration by parts of the deterministic drift against the Brownian increments.

Put $\mu=s\lambda$. The remaining exponential integral lies between killed heat matrix elements with potential $\mu/y$, duration $2L$, and endpoint weights $w,w$ below and $1,1$ above. Truncate the potential as before. The square estimate with $\eta=0$ bounds the upper matrix element by $\exp(2L\mu^2/2)$.

For the lower one use $v(y)=c_s y e^{-\mu y}\chi(y)$ where $\chi$ is smooth, one on $[0,1/2]$, zero near one, and between zero and one. Take $c_s>0$ small enough that $v\le w$ for $\lambda\ge1$, possible by concavity of $w$ on $[0,1]$. Positivity of the kernel permits this replacement. By the spectral theorem and Jensen's inequality the matrix element at $v,v$ is at least its squared norm times the exponential of $2L$ times the Rayleigh quotient. Pass to the limit in the truncated potential. The squared norm is comparable to $\mu^{-3}$ and the quotient is $\mu^2/2-o(1)$ by the same square identity, since the only loss involves $\chi'$ away from zero. This proves (12).

## Concentration under the weight

Normalize $e^{\lambda J}d\rho_\lambda$ to a probability. For any fixed $0<\delta<1/2$, under this probability
$$
             |J/\lambda^2-1/2|\le\delta
$$
with probability tending to one. Indeed use (12) at $1\pm h$ and 1 and exponential Markov bounds. Each exceptional probability has upper log rate at most $h^2/4-h\delta<0$ in units of $\lambda^3$ for small $h>0$.

Removing the weight on this interval gives
$$
 \Pr\big(I\ge(1/2-\delta)\lambda^2\big)
        \ge \exp\{(-1/3-\delta+o(1))\lambda^3\}.
$$
For fixed $\zeta>0$ take $\lambda=(1+\zeta)\sqrt{2t}$, choosing $\delta>0$ small enough that the lower endpoint exceeds $t$. Let $\delta$ and then $\zeta$ decrease to zero. This proves Theorem B.


# An exact finite sample check

Slice the unit cube at total strength $C=c$ with $q<c<q+1$, $q=0,\ldots,n-1$. A survivor map $f$ is nondecreasing, with $0\le f(j)<j$, and vanishes through rank $q$. Append $f(n+1)=n$. Put
$$
 z=f(q+1),\quad d_j=f(j+1)-f(j)\quad(q<j\le n),\quad
 a_j=\begin{cases}j(j+1)&j<n,\\ n&j=n.\end{cases}
$$
The $z$ highest thresholds exceed $c/(q+1)$, in an interval of length $1-c/(q+1)$. Each of the remaining bins has upper end $c/j$, lower end $c/(j+1)$ (zero for $j=n$), width $c/a_j$ and occupancy $d_j$.

To realize the density in $dc$, one of the thresholds must be exactly the upper end $c/j$ of a bin, with $f(j)=j-1$. Conversely such a marked threshold has rank $j$ and realizes the maximum because $f(i)<i$ at every rank. Other coincidences are null sets. In the multinomial volume of the bins replace one width $c/a_j$ by $dc/j$ for each possible mark. This is the Jacobian from the marked coordinate to the total force, with all others integrated at fixed $c$. The resulting mass is
$$
 \frac{n!}{z!\prod_{j>q} a_j^{d_j}d_j!}
 \left(\sum_{j>q:\ f(j)=j-1}\frac{d_j a_j}{j}\right)
 \int_q^{q+1} c^{n-1-z}\left(1-\frac{c}{q+1}\right)^z dc . \tag{13}
$$
Sum by the number of iterates of $f$ needed to reach zero from $n$. Every integral is rational. For instance $n=4$ gives masses $0,1/32,161/288,59/144$ for one through four rounds.

## The longest possible cascade

For $n\ge2$, $T_n=n$ requires $f(j)=j-1$ throughout and allows exactly two slabs, $q=0$ and $q=1$. All bins have one point, including the top interval when present. In the first slab the sum of mark factors is $n(n+1)/2$. In the second slab rank one is excluded and the product of inverse widths' coefficients loses a factor of two. Hence
$$
 \Pr(T_n=n)=\frac{n+1}{2n!}
   +\frac{n(n+1)-4}{n!}\int_1^2 c^{n-2}(1-c/2)\,dc .
$$
In particular the log probability is $-n\log n+O(n)$ by Stirling's formula. Extension of (1) to $b_n=n-1$ would be false.

A separate calculation divides through by the largest threshold. The other $n-1$ values then have independent uniform laws. There is an atom at normalized capacity one (rank one marks the maximum). For $n>1$ its maps use $q=1$ and $z=1$ with no additional mark, evaluating the remaining bin volumes at $c=1$. For $c>1$ the top interval already contains the fixed threshold one. Thus in (13) replace $n!$ by $(n-1)!$, $z!$ by $(z-1)!$, and the last exponent $z$ in the integrand by $z-1$, requiring $z\ge1$. The power of $c$ stays unchanged. All 55 probabilities through ten fibers agree exactly.

The table is accompanied by direct simulation with the maximum threshold scaled to one. This is valid by homogeneity and the conditional uniform law below the largest order statistic. For a separate check on integer examples, raising the load only at stable configurations gives the same capacity. Indeed when $h$ fibers can survive a proposed load, an initial set containing the strongest $h$ retains them through all rounds at that load. During quasistatic loading with equality removed, the first step that removes a member of the strongest maximizing set must reach capacity, and every proposed load is at most capacity.

## Why the diagonal limit is difficult

Theorem A controls rounds lost by truncating very small gaps **in mean**. Such control could miss the entire probability in (1). In the proof of Theorem B the favorable region has width of order $\sqrt t$ in landscape coordinates and the test function is concentrated at gaps of order $1/\sqrt t$. At $t=b_n/r$ this suggests rank intervals of order $\sqrt{nb_n}$ and decrements of order $\sqrt{n/b_n}$. Both fit the continuum approximation for (1), but this argument gives no estimates on atypical discrete jumps at the required exponential scale.


# Relation to the physics literature

- C. Roy, S. Kundu and S. S. Manna, [Scaling forms for relaxation times of the fiber bundle model](https://doi.org/10.1103/PhysRevE.87.062137), Physical Review E **87**, 062137 (2013). See [preprint](https://arxiv.org/abs/1306.4817v1), equations (7) and (15) and Figure 5. They study sample strength and the average number of rounds on either side, with numerical evidence for exponent $1/3$. We use exact one-sided limits at each finite $n$. A load bracket of finite width need not give the very same counts.
- S. Roy, S. Biswas and P. Ray, [Failure time in heterogeneous systems](https://doi.org/10.1103/PhysRevResearch.1.033047), Physical Review Research **1**, 033047 (2019). See the marginal loading procedure on page 2, Figure 5(a) and the Appendix of the published paper. They give finite-size numerical fits including a log-normal description in the mean-field regime. Theorem B excludes a log-normal asymptote for the limiting law in our exact right-limit experiment. It does not assess the quality of fits at their sample sizes.

## Reproduction and scope

The companion calculation uses (13) with rational arithmetic, then tests the recurrence and the two endpoint slabs separately. With 200,000 direct draws per size for $2\le n\le10$, the largest absolute discrepancy over the bins was below 2.30 binomial standard deviations. A second experiment with 512 samples of size 262,144 gave scaled averages about 1.91 and 3.93 on the two sides. The simulated uniforms use finite integer grids. These checks are diagnostics. The continuum arguments and tail bounds do not use them.

Theorems A and B are submitted for scrutiny as partial progress. We know no proof or counterexample for the full range in (1).
