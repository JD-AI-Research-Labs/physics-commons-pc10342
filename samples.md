# Two stationary samples in a cube

Fix $d\ge2$ and let $Q_n=\{1,\ldots,n\}^d$. Walks are simple symmetric, killed on exit. The sleep rate $\lambda\in(0,\infty)$ is the same at each site. Write $\pi_n$ for the stationary law of the driven process on $Q_n$. Throughout, positive constants $c,C$ may change from use to use and depend on $d$. Further dependences are indicated. All estimates will be uniform in the sleep rate.

For independent $\sigma,\sigma'\sim\pi_n$ write $\sigma(J)$ for the number of sleepers in $J$ and $\sigma(f)=\sum_x f(x)\sigma(x)$. Put
$$
 Z_n=\max_{I}\frac{|\sigma(I)-\sigma'(I)|}{n^{9\theta} l^{d-10\theta}},
 \qquad l=\operatorname{side}(I).
$$
Here $I$ ranges over dyadic cubes in $Q_n$, products of integer intervals $[1+j2^k,1+(j+1)2^k)$ with $k$ a common nonnegative integer and $j$ nonnegative integers. The main fluctuation estimate is
$$
 \|Z_n\|_p\le D . \tag{1}
$$
We will take $p$ a sufficiently large integer depending only on $d$, $\theta=100(d+1)^2/p<1/100$ and $D<\infty$ depending only on $d,p$. In particular
$$
 |\sigma(J)-\sigma'(J)|\le C Z_n n^{9\theta} l^{d-10\theta} \tag{2}
$$
for every rectangular box $J$ in the host with sides at most $l$. Indeed cover it by maximal contained dyadic cubes. At side $s$ their number is at most $C(l/s)^{d-1}$ since each is within $2s$ of a face. Sum using $1-10\theta\ge 1/2$. Integrating over coordinate thresholds, the same estimate holds for tests supported on such boxes which are products of one-dimensional tent functions of height one. By Jensen's inequality, (1) at size $h$ gives
$$
 \|\sigma(f)-\mathbb E_{\pi_h}\sigma(f)\|_p\le C D h^{d-\theta}
 \quad(\sigma\sim\pi_h) \tag{3}
$$
for such tests on that cube and for box indicators.

## 1. Sampling and replay

We give details to separate deterministic boundary inputs from the random ones in the actual stabilization. Use independent stacks as in [Levine and Liang, §1.3 and Theorem 1](https://arxiv.org/pdf/2110.14008). Each site has independent uniform neighbor directions for its successive jumps. A bit before each jump records whether there is at least one preceding sleep attempt since the previous jump or the start. The bits are independent of directions and each other, with probability $\lambda/(1+\lambda)$ of one. A sleep attempt takes effect only at a singleton. An arrival wakes a sleeper and forces a further jump with company.

With all initial particles active, the number of jumps emitted from a site with a total of $j$ initial and arriving particles is $j-\xi(j)$, where $\xi(j)$ is the bit at rank $j$ and $\xi(0)=0$. This is a nondecreasing function of $j$. Together with the arrivals given by the jump prefixes, these equations have a least solution, obtained by sending forced jumps until stable. No legal sequence can first exceed a solution because the available input then never exceeds the input in the solution. Stabilization is almost surely finite by giving each label an independent walk to killing and pausing it during sleep. Starting one active per site gives exactly $\pi_n$. Indeed, extras can first be sent to exit with company, leaving one active per site and fresh stacks. By abelianness we could instead have stabilized the initial configuration before adding the extras. Thus the law is invariant under every deterministic drive. Under uniform driving the empty state is accessible by prescribing additions and jumps, giving uniqueness.

Use this sampler for each of the two independent samples. Let $u_x$ be the jump counts in the first, $u'_x$ in the second, zero off the host. For a cube $B$ of sites inside $Q_n$ and deterministic nonnegative integer counts $k_y$ at all its exterior neighbors $y$, replay the stabilization in $B$. This means adding to the original input in $B$ every arrow entering it from the prescribed prefixes, then stabilizing with the original internal stacks, killing at exits from $B$. Prescribe zero outside $Q_n$. Denote the output and jumps by $\sigma_B^k,u_B^k$. For each fixed prescription output has the translated stationary law in $B$ since the extras are independent of internal stacks. Replays on disjoint sets of stacks, including the exterior neighbors, are independent.

On common stacks $u_B^k$ is nondecreasing in the prescriptions. At the actual counts $k_y=u_y$ the replay gives precisely the internal jumps and the true output restriction. Indeed the internal subsequence of actual jumps can still be performed when all exterior arrivals are advanced to the start, by the nondecreasing site response. The final counts solve the internal equations, so least action gives equality. This argument also works for other deterministic all-active inputs. Compare [Titov, PC-12562, §§2–3](https://github.com/DTitovAI/physics-commons-research/blob/e1b124ffec3a896e39c252a8ded274fafcdafd11/pc-12562-shrinking-band/proof.md) and [Johnson, Junge and Meisel, Lemma 3.1](https://arxiv.org/pdf/2609.31843).

## 2. Arrow fluctuations

Write $P$ for the killed one-step kernel, $A=I-P$ and $G=A^{-1}$. A subscript $B$ denotes the killed operators on $B$. With failure probability at most $C e^{-c\sqrt n}$,
$$
 0\le u_x\le K n^2,\qquad
 \|u-G(\mathbf1-\sigma)\|_\infty\le n^{7/4}. \tag{4}
$$
Here $K$ is a sufficiently large constant depending only on $d$. We record also that for a **fixed** replay with $0\le k_y\le K_1 n^2$, $K_1$ any fixed constant, the analogous bound is
$$
 \|u_B^k-G_B(\mathbf1-\sigma_B^k)-H_B k\|_\infty\le n^{7/4},
 \qquad \|u_B^k\|_\infty\le C_{K_1} n^2, \tag{5}
$$
where $H_B k(x)$ is the mean of $k$ at the first exit site of a walk from $x$. Constants in the failure probability can depend on $K_1$. These bounds apply to a fixed prescription chosen using an independent sample, by conditioning.

For a proof let $g=G_B(x,\cdot)$, extended by zero, and let $M_B(g)$ sum $g(z)-P_Bg(y)$ over jumps $y\to z$ starting in $B$. For a fixed replay, at any time with counts $v$ and current masses $\nu$,
$$
 v_x=(G_B(\mathbf1-\nu))(x)+H_B k(x)+M_B(g)+E_B(g).
$$
This is mass balance, using $A_B g=\mathbf1_x$. Here $E_B(g)$ is the centered sum of weights $g(z)$ from the prescribed outside arrows, assigning zero to misses. Its mean term is $H_B k(x)$ by the last-step formula for the exit distribution. For the full host take both exterior terms zero.

Stop at stabilization or when the first count reaches $K_2 n^2$ rounded up, with $K_2$ a sufficiently large constant. At a departure the direction is still fresh. For the internal centered sum, the sum of squared predictable bounds on its increments is at most
$$
 C K_2 n^2\sum_{y\sim z}(g(y)-g(z))^2
 \le C K_2 n^2 g(x)\le C K_2 n^3 .
$$
The energy identity follows by summing $g A_B g$. Visits to $x$ are bounded by visits to its first coordinate before that coordinate exits the interval, of mean at most $C n$ by the one-dimensional Green formula and the holding probability $1-1/d$. The external sum has the same square bound with $K_1$, using boundary edges with $g(y)=0$. For a martingale difference of absolute bound $b$ known before the draw, the conditional moment generating function is at most $\exp(t^2b^2/2)$. Iterating with the accumulated squared bounds subtracted in the exponent and optimizing gives failure probability at most $C e^{-c\sqrt n}$ at threshold $n^{7/4}$ for the combined noise, even after summing over $x$. The stopping cap cannot be reached on this event of small noise, since $G_B\mathbf1\le C n^2$ by the same coordinate comparison and $H_B k\le K_1 n^2$. This proves (4) and (5).

## 3. A one-sided test

Use an integer center $z$ and radius $s$, with $B=z+(-s,s)^d$ on the lattice and
$$
 f_z(x)=\prod_i (1-|x_i-z_i|/s)_+ .
$$
The coordinate second differences in $B$ are nonpositive. Thus $A_B f_z\ge0$. Every import has weight at most $1/s$. The exact identity is
$$
 \sigma_B^k(f_z)=s^d+\text{weight of imports}
          -u_B^k(A_B f_z)+M_B^k(f_z) . \tag{6}
$$
Here $u_B^k(g)$ denotes summation against $g$ and the martingale counts jumps starting in $B$. For the true restriction and for each fixed replay in (5),
$$
 |M_B(f_z)|\le n^{5/4}s^{(d-2)/2} \tag{7}
$$
except with probability at most $C e^{-c\sqrt n}$. For the true restriction use the global exposure, recording only jumps starting in $B$, including exits from it. Its centered sum agrees with that in the replay at the actual counts since only the prefixes matter. Up to the corresponding caps there are at most $C n^2 s^d$ such increments of absolute value at most $2/s$.

Consequently, if $k^-\le u$ at the exterior neighbors, with differences at most $w$, then, when the indicated bounds hold,
$$
 \sigma(f_z)\le \sigma_B^{k^-}(f_z)+C w s^{d-2}
                       +2n^{5/4}s^{(d-2)/2}. \tag{8}
$$
Indeed at most $C w s^{d-1}$ extra arrows can enter and we can drop the jump difference with a known sign. Conversely an upper prescription gives a lower bound with the errors subtracted. These inequalities compare weighted counts without any monotonicity assumption on individual sleeper indicators.
