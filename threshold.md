# Identifying the limit and amplifying the power bound

Let $m_*$ be the constant from [(20)](mean.md). This section identifies it with $\rho=\rho_c(d,\lambda)$ for the Poisson initial condition and proves, for each $0<a<1$, a bound
$$
 \Pr_{\pi_n}\big(\big||\sigma|/n^d-\rho\big|>C n^{-\gamma}\big)
 \le e^{-n^{d-a}}
 \quad(n\ge n_0) . \tag{27}
$$
Here $\gamma>0,C,n_0$ depend only on $d,a$.

The transfer method in this section is from [Titov, PC-12562, §4](https://github.com/DTitovAI/physics-commons-research/blob/e1b124ffec3a896e39c252a8ded274fafcdafd11/pc-12562-shrinking-band/proof.md), who credits Y. Shmalo for the determinant comparison, trace collars and local activity test. We include the arguments to make the inputs and limiting order explicit. The new power rate enters through [(23)](contacts.md).

## 1. Two infinite-volume facts and the lower bound

The criterion of [Rolla and Tournier, Proposition 10](https://arxiv.org/pdf/1507.04732) implies that for i.i.d. Poisson active input of mean $q<\rho$, the expected number exiting $Q_n$ is $o(n^d)$. It also implies $\rho\le1$ by the deterministic capacity bound. For $q>\rho$ the jump counts at every fixed site diverge almost surely in increasing centered boxes by [Rolla, Theorems 2.7 and 2.13 and §2.3](https://arxiv.org/pdf/1906.05037). Indeed the instruction counts increase to the infinite-volume odometer, and there are almost surely infinitely many jump instructions in each stack. These facts are used at fixed $q,\lambda$ only.

The total after stabilizing any deterministic all-active input is stochastically bounded above by the stationary total. As in [Forien, Lemma 7 and §6.2](https://arxiv.org/pdf/2502.02579), first legally move excess particles until at most one active remains per site. This leaves fresh stacks. Adding missing active particles increases the total in stochastic order. To see the latter, force the added particles alone to exit, ignoring their sleep by acceptable topplings, and then legally stabilize the original input on the unused stacks. The resulting total has the original input's law. Least action bounds legal exits of the augmented input by those in this procedure. This proof works in every dimension. Applied to the subcritical Poisson input it gives $m_*\ge q$, hence $m_*\ge\rho$.

## 2. Counting possible transfers

Consider a finite absorbing network on $V$ with substochastic arrow matrix $Q$, from every site of which killing is accessible. For $J\subseteq V$ put $\Delta_J=\det(I-Q_{JJ})$. This is the probability that one independent arrow per site of $J$ contains no directed cycle in $J$, by inclusion-exclusion over cycles. Write $I(v)$ for the arrivals in $V$ from prefixes of $v_x$ arrows at sites $x$. For every signed integer source $b$,
$$
 \sum_{v\in\mathbb Z_{\ge0}^V} \Pr(v=b+I(v))\le1/\Delta_V . \tag{28}
$$
Indeed, when $b_x>0$ the first arrow from $x$ is compulsory. Delete it and transport one unit of source along it, losing the unit at killing. This bijects the nonnegative solutions before and after the step. Follow positive units until all are killed or cancel negative units. This terminates almost surely by absorption with fresh unused stacks. A nonpositive residual with a strict negative entry admits no solution by summing the equations. Thus the expected count is at most that for zero source, say $H$, with equality for every nonnegative source.

To compute $H$, start with source one everywhere. The compulsory routing to the sink gives a unique balance whose last arrows are acyclic. Indeed a last departure along an internal arrow forces a later departure at its destination. Any extension of this balance is made up of extra arrows balanced on their support, so their last arrows contain a cycle. Every balance extends the compulsory prefixes. In the expected count of acyclic balances, remove one last arrow from each site. For each fixed acyclic family of removed arrows the remaining balance has a nonnegative source, the arrivals from that family. Conversely every such balance has the required extension when the next arrows are the designated family. For fixed lengths those next arrows are independent of the prefixes. Summing nonnegative terms gives $1=\Delta_V H$, proving (28).

Partition $V$ into blocks. For stationary output and any event $E$ on the configuration,
$$
 \Pr_{\pi_V}(E)\le
 \frac{\prod_B\Delta_B}{\Delta_V}\,\Pr_{\otimes_B\pi_B}(E). \tag{29}
$$
In the product law each block kills on exit. To prove this, start two active at each site and sum over deterministic guesses of the vector $k$ of cross-block arrivals. Replay each block independently with the guessed additions, requiring consistency of the resulting cross-block exports with $k$. The true arrivals give a consistent replay.

Within a block first route excess over one until there is one active everywhere. Then stabilize those particles on fresh stacks. Let $h$ denote all cross-block arrivals in the second stages. The joint law of second-stage outputs and $h$ for a fixed guess is independent of the first-stage histories. If $v$ is the vector of first-stage counts, consistency requires
$$
 k=h+I_{\rm cross}(v),\qquad v=\mathbf1+h+I(v).
$$
Hence $v,h$ determine the guess. For fixed $h$ we sum over prefixes meeting these constraints, using a fixed routing order, so there is no factor for the number of schedules. Each $v_x$ is positive. Its last arrows are acyclic inside each block because an internal arrival at a site keeping one forces a later departure. Delete those arrows. The remaining balance has source $h$ plus the arrivals from the deleted arrows. At fixed lengths apply independence and then (28), giving the factor in (29). Finally sum over $h$. This counts consistent guesses from above without conditioning on actual boundary counts.

We need a variant for arbitrary deterministic all-active inputs $b$ on $V$. Mark a block as good if every site sends a first-stage arrow in the replay at the actual imports. Retained first-stage masses are then one at all sites of that block. For any specified collection of blocks required to be good and any event on their final configurations the upper bound uses the product of their stationary laws, multiplied by
$$
 2^{|D|}\frac{\prod_{B\text{ required}}\Delta_B}{\Delta_V}, \tag{30}
$$
where $D$ consists of the other sites. Indeed, the first-stage retained vector $T$ has at most $2^{|D|}$ choices, and for fixed $T$ the second stages have the product law from $T$. Replace the second equation above by $v=b-T+h+I(v)$. Delete last arrows only on the required blocks, allowing a signed residual in (28). One required block can instead be an always-awake routing set, initially supplied at least one per site. Empty that block during stage one. Its last arrows are again acyclic within the block, $T=0$ there and it has no second stage. Its determinant is included in (30).

## 3. Separated cells

In the host $U=Q_n$ use disjoint cells of side $l$ placed with period $l+1$ in each coordinate, leaving one layer of grid sites between cells. Use only full cells and let $\Gamma$ be all remaining sites. Trim each cell by $w$ sites per face, $1\le w<l/2$, retaining its core. Write $C_0$ for the union of cores, $W$ for all trimmed collars and $V=C_0\cup\Gamma$. On $V$ use the trace kernel
$$
 Q=P_{VV}+P_{VW}(I-P_{WW})^{-1}P_{WV},
$$
where $P$ is the killed walk in $U$. It skips excursions through collars. Take each core as a block and all of $\Gamma$ as a single block. Leaving a cell forces a grid hit or killing, so the killed trace on one core is the trace inside its isolated cell.

Let $Z$ be the trace stationary total, $Y$ the isolated trace core stationary total and $S_U,S_l$ the ordinary stationary totals in $U$ and a side-$l$ cube. In stochastic order
$$
 Z\le_{\rm st} S_U\le_{\rm st} Z+|W|,\qquad
 Y\le_{\rm st} S_l\le_{\rm st}Y+l^d-(l-2w)^d . \tag{31}
$$
Set every collar sleep bit to zero or to one. The jump equations show that increasing sleep bits decreases jumps and hence losses. With no sleep in the collars, route the initial collar particles to retained sites or exit and send surplus over one on retained sites away with company. With certain sleep, reserve one per collar site and pass all excess through. The remaining dynamics in both cases use fresh trace directions, by revealing excursions only as needed. This proves (31), including the isolated case.

The logarithm of the determinant factor in (29) is at most $C |U|w^{-d}$. In fact, with $D_J=\det(I-P_{JJ})$, Schur complements give the factor
$$
 \frac{D_{\Gamma\cup W}D_{C_0\cup W}}{D_U D_W}.
$$
In the expansion $-\log D_J=\sum_{j\ge1}{\rm tr}(P_{JJ}^j)/j$ only loops meeting both the grid and a core survive. Such loops move at least $w/2$ from their starting point. For length $2j$ the free return probability with that displacement is at most $C j^{-d/2} e^{-c w^2/j}$. Indeed split at half time and reverse the second half if needed. Apply the maximal bounded-increment bound in the half reaching that displacement and the free point-probability bound in the other half. The latter follows by Fourier inversion of $(d^{-1}\sum_i\cos t_i)^j$, with Gaussian bounds near the two points of absolute value one. Odd returns vanish. Summing with weights $1/(2j)$ gives the stated cost.

## 4. Supercritical comparison

Fix a small $\xi>0$. Take $l$ large, $w=\lfloor\xi l/(8d)\rfloor$ and $U=Q_{m(l+1)-1}$ with $k=m^d$ cells. The grid occupies at most $C k l^{d-1}$ sites. The determinant cost is at most $\exp(C \xi^{-d} k)$. By (20), (3) and (31),
$$
 p_l=\Pr(Y<(m_*-2\xi)l^d)\longrightarrow0
 \qquad(l\to\infty).
$$
Choose $l$ large enough that $4 e^{1+C\xi^{-d}}p_l^\xi<1$ and $1/l<\xi$. Keep $l$ fixed henceforth.

Take any $q\in(\rho,2)$ and start with independent Poisson active counts of mean $q$, plus one extra at each grid site. Suppress sleep on the grid and in the collars. Jump counts dominate those of the unmodified Poisson input by the site equations. Route initial collar particles to $V$ or killing, then use the trace process, without sleep on the grid. Conditional on the preliminary routing, the unused stacks give fresh trace instructions. Equivalently expose each excursion from $V$ in the no-sleep region as a single arrow upon departure. The jump counts at grid sites are the numbers of these trace departures there.

As $m\to\infty$, the fraction of cores failing to be good in the actual replay tends to zero in probability. For a cell deep in the host, a grid site adjacent to its exterior has a diverging number of departures in probability by the supercritical comparison and the first section, using centered subboxes about that site. A trace departure there has a fixed positive probability of entering the core by a straight crossing of its collar. Thus the number of imports to a chosen site of that core diverges in probability. For this inference one may first examine a deterministic large prefix of trace arrows and subtract the probability that fewer than this number are used. In the first stage of the core replay all imports are supplied up front and each site keeps at most one. Repeating the prefix argument along paths inside the fixed connected core forces diverging first-stage counts throughout. These bounds are uniform as distance to the outer boundary grows. The omitted boundary layer has vanishing fraction, and averaging then using Markov proves the assertion.

Condition on the trace input and apply (30) with the routing grid and all but at most $\delta k$ cores required good, summing over choices. Beyond the determinant cost from §3, the extra factor is at most $2^k(2^{l^d}/\Delta_*)^{\delta k}$, where $\Delta_*>0$ is the fixed core determinant. Choose $0<\delta<\xi$ so the parenthesized power is at most $e^k$. For each choice the product probability that at least $\xi k$ required cores fall below the displayed mass threshold is at most $2^k p_l^{\xi k}$. The choice of $l$ absorbs the costs, uniformly over the trace input. With probability tending to one at least $(1-\xi-\delta)k$ cores therefore retain at least $(m_*-2\xi)l^d$ particles each.

The available total divided by $k l^d$ is at most $q+C/l+o(1)$ in probability. Taking $m\to\infty$ forces $m_*\le q+C\xi$. Let $q\downarrow\rho$ and $\xi\downarrow0$. This completes the identification without quantitative assumptions on infinite-volume fixation or activity.

## 5. Nearly volume-order exponents

Fix $0<a<1$ and take $b=a/(2d)$, $l=\lfloor n^b\rfloor$. Use all full periods in the side-$n$ host. There are $k\asymp n^{d-bd}$ cells, and the uncovered fraction including the grid is $O(1/l+l/n)$. Choose
$$
 0<\gamma< b\min\{\tau/3,1/(20(d+1))\},\qquad
 \xi=n^{-\gamma},\qquad w=\lfloor\xi l/(8d)\rfloor .
$$
For each isolated trace core, (23) and (31) give
$$
 \Pr\big(\big|Y/l^d-\rho\big|>2\xi\big)\le C e^{-c l^{1/20}} .
$$
Under the product law, at least $\xi k$ exceptional cores cost at most $2^k(C e^{-c l^{1/20}})^{\xi k}$. This absorbs the determinant cost $\exp(C\xi^{-d} k)$ with at least $e^{-k}$ to spare, since $\xi^{d+1}l^{1/20}\to\infty$. Thus by (29) the trace total is within $C\xi |U|$ of $\rho |U|$ except with probability at most $e^{-k}$. The gap sites and exceptional cores each cost at most $C\xi |U|$. Now (31) bounds both tails for the original total with another collar error of at most $\xi |U|$. Since $k\asymp n^{d-a/2}$ this gives (27) for large $n$.

## 6. General finite sets

As a consequence let $U\subset\mathbb Z^d$ be finite nonempty, with inner vertex boundary $\partial U$, and put $R=|U|/|\partial U|$. For each $0<a<1$, constants $C,\gamma'>0$ depending only on $d,a$ give
$$
 \Pr_{\pi_U}\big(\big|S_U/|U|-\rho\big|>C R^{-\gamma'}\big)
 \le e^{-|U|^{1-a}}. \tag{32}
$$
Indeed use $b=a/(2d)$, $l=\lfloor R^b\rfloor$, $\xi=R^{-\gamma'}$ with $\gamma'$ in the same range as $\gamma$ in §5. Tile the lattice by periods of side $l+1$, using only complete tiles contained in $U$. Every other tile meeting $U$ contains a boundary vertex by connectivity of the tile. The uncovered fraction, including grid sites, is at most $C/l+C(l+1)^d/R=O(\xi)$. For large $R$ this gives $k\asymp |U|/l^d$ complete cells. The determinant cost proof in §3 applies verbatim because any exit from a cell hits the gap or is killed. Thus the same product estimate as in §5 gives failure probability at most $2e^{-k}$, enough since $R\le |U|$ and $bd=a/2$. For bounded $R$ enlarge $C$. This proves (32) and in particular the common stationary density along every exhaustion with vanishing boundary fraction.


## 7. A local consequence and avalanches

Let $B$ be any cube of side $l$ inside a finite $U$. In dimensions $d\ge3$, uniformly over $U$, for some $C,\gamma>0$ depending only on $d$,
$$
 \Pr_{\pi_U}\big(\big|\sigma(B)/l^d-\rho\big|>C l^{-\gamma}\big)
 \le C e^{-c l^{d-1/2}}. \tag{33}
$$
In dimension two the same bound holds when $U$ is contained in a side-$n$ cube and $l\ge C(\log(2n))^2$.

Indeed in (29) separate $B$ and its complement in $U$. In the logarithm of the cost, only loops meeting both parts appear. Every such loop meets some inner boundary point of $B$. For length $j$ rotate it to start there, at a cost at most $j$ canceled by the factor $1/j$ in the logarithm. Thus the log cost is at most $\sum_{x\in\partial B}\sum_{j\ge1}P^j(x,x)$, with $P$ killed on exit from $U$. The free point bound in §3 gives $C l^{d-1}$ in dimensions at least three. In dimension two the sum up to $j=n^2$ costs $C l\log(2n)$. For larger times use the point bound on the second half and the survival bound $C e^{-c j/n^2}$ on the first half, by iterating the mean exit time bound. Thus the same planar cost applies to the full sum. Under the stated size condition this is at most $l^{d-1/2}/2$ after adjusting its constant. Using (27) at $a=1/2$ proves (33).

For an insertion site with a whole cube of radius $m$ in the maximum norm available in $U$, use (33) at $l=2m-1$ on the centered inner cube. Starting from stationarity, add $k=\lceil 3C l^{d-\gamma}\rceil$ particles at that site one at a time, stabilizing between additions. Here we may take $\gamma<1$. Both endpoint configurations have the stationary law. If no avalanche reaches distance $m$, the count in this inner cube must increase by exactly $k$. By (33) this is unlikely for large $m$. A union bound over the identical marginal laws of the avalanches gives probability at least $c m^{-d+\gamma}$ of reaching that distance in a single addition, with the same restriction on $l$ in the plane. This is the conservation argument of [Johnson, Junge and Meisel, §4](https://arxiv.org/pdf/2609.31843).
