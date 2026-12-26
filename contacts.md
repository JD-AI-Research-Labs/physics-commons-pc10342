# Stretched exponential tails from supporting paraboloids

Use the constants and deterministic limit from [the mean estimate](mean.md). We improve the error probability by considering many local tests forced by a large deviation of the potential. We do not assume any prior identification of $m_*$. Set
$$
 \tau=\kappa/(4d),\qquad \epsilon=n^{-\tau}.
$$
We will show
$$
 \Pr_{\pi_n}\big(\big||\sigma|-m_* n^d\big|>C n^{d-\tau/3}\big)
 \le C e^{-c n^{1/20}}. \tag{23}
$$

## 1. Local tests

Put $w=G((1-m_*)\mathbf1)$ and $h=G(m_*\mathbf1-\sigma)$, extended by zero at the exterior neighbors. Here $h$ is a single-sample centered potential. On (4), $|u-w-h|\le n^{7/4}$. For any host side $m$ the bias satisfies
$$
 \|G_{Q_m}(\mathbb E_{\pi_m}\sigma-m_*\mathbf1)\|_\infty
 \le C m^{2-\kappa/d}. \tag{24}
$$
Indeed use the odd extension and the heat integral as in [the proof of (10)](grids.md). At times up to $m^{2-\kappa/d}$ use contraction and the source bound one. For the remaining times up to $m^2$ the kernel is on scale $R=\sqrt v\ge m^{1-\kappa/(2d)}$ and the box summation by parts gives a bound $C m^{d-\kappa} R^{-d}\le C m^{-\kappa/2}$ by (20). After $m^2$ the torus estimate in that proof gives the same bound times $C e^{-c v/m^2}$. Integrate and use $d\ge2$.

Let $L=\lfloor n^{9/10}\rfloor$ and let $B_x=x+[-L,L]^d\subset Q_n$. For a fixed prescription $k$ at its exterior neighbors with $0\le k_y\le K n^2$, the input in $B_x$ is one active per site plus the prescribed imports. By (5), (21), (24) and stationarity of the replay,
$$
 \big|u_{B_x}^k(x) - w(x) - H_{B_x}(k-w)(x)\big|\le \epsilon L^2/4
 \tag{25}
$$
except with probability at most $C n^{-40(d+1)^2}$. Here $H$ averages exterior values at first exit. Indeed $w=G_{B_x}((1-m_*)\mathbf1)+H_{B_x}w$ on that box. Both $n^{7/4}$ and $C L^{2-\kappa/d}$ are $o(\epsilon L^2)$. The remaining failure probability is at most $C(L^{-\theta}/\epsilon)^p$ by (21) and Markov's inequality, with $p\theta=100(d+1)^2$.

## 2. A large deviation forces many failures

For a fixed $x$, take a deterministic family of prescriptions using both signs $e=\pm1$ and the polynomials
$$
 v(y)=a+p_0\cdot y-\epsilon |y|^2
$$
where $a,p_0$ have integer coefficients of magnitudes at most $C_d n^2,C_d n$ respectively. Use $w(y)+e(v(y)+2n^{7/4})$, rounding up for $e=1$, down for $e=-1$, and clipping to $[0,K n^2]$. Use zero at true sinks. There are at most $C n^{d+2}$ such tests. Say that $x$ is bad if one of them violates (25). This event depends only on stacks in $B_x$ and at its exterior neighbors. In particular
$$
 \Pr(x\text{ is bad})\le C n^{-30d}.
$$

Suppose that $\max_{Q_n} e h>10d\epsilon n^2$ for some sign $e$. For each real slope $p_0$ in the Euclidean ball of radius $\epsilon n$, maximize
$$
 e h(y)-p_0\cdot y+\epsilon |y|^2
$$
over $Q_n$. At a maximizer $x$, choosing $a$ to be this maximum gives $e h\le v$ with equality at $x$. We call $x$ a contact point. We have $e h(x)\ge c_d\epsilon n^2$. Both $|a|\le C_d n^2$ and the bounds
$$
 \|\nabla h\|_\infty\le C n,\qquad
 \|\nabla^2 h\|_\infty\le C\log(2n) \tag{26}
$$
follow from the heat integral, with the differences on the odd extension. In fact for the bounded source use the kernel bound from (10) summed in absolute value, giving $C(1+v)^{-j/2}$ up to time $n^2$ for $j=1,2$ and the torus decay thereafter. Hence $x$ has distance at least $c_d\epsilon n$ from the sinks. For large $n$ even the exterior neighbors of $B_x$ are inside the host.

On (4), **every such contact is bad**. Round $a,p_0$ to integers, changing $v$ by at most $C_d n$ throughout the host. The associated prescription from the list satisfies
$$
 e(k_y-u_y)\ge0,\qquad e(k_y-w(y))\le v(y)+3n^{7/4}
$$
where $v$ on the right is the original polynomial. Indeed the padding covers rounding and the error in (4). Clipping preserves the first inequality and can only improve the second, since $u$ is within the clipping interval. Monotonicity then gives $e u_{B_x}^k(x)\ge e u_x$. If (25) held, we would obtain
$$
 v(x)-n^{7/4}\le e(u_x-w(x))
 \le H_{B_x}v(x)+3n^{7/4}+\epsilon L^2/4.
$$
But $A v=\epsilon$ and $H_{B_x}v(x)=v(x)-\epsilon\,\mathbb E_x T$, with $T$ the first exit time. The martingale $|X_j-x|^2-j$ gives $\mathbb E_x T\ge L^2$. This contradicts the preceding inequality for large $n$.

Partition the lattice into cubes of side $L$. In each cube the set of slopes supporting a contact has diameter at most $C L\log(2n)$. Indeed at a contact a slope component lies between the forward and backward differences of $e h(y)+\epsilon |y|^2$ in that coordinate. These differences vary by at most $C L\log(2n)$ across the cube by (26). By volume comparison with the ball of slopes there must be at least
$$
 c\left(\frac{\epsilon n}{L\log(2n)}\right)^d
$$
distinct cubes containing bad sites. Color the cubes by their index vectors modulo five. Within each color these events depend on disjoint stacks and are independent. Each has probability at most $C n^{-29d}$ by a union bound over possible sites. For large $n$ a color must have at least $\lceil n^{1/20}\rceil$ bad cubes. A union bound over subsets, using at most $C n^d$ cubes in all, costs at most $C e^{-c n^{1/20}}$. Adding the failure of (4) proves $\|h\|_\infty\le10d\epsilon n^2$ with this error probability.

## 3. From potential to total mass

Take a product of smooth cutoffs between zero and one supported inside the cube, equal to one except within distance $2r$ of the boundary, with $r=\lfloor n^{1-\tau/3}\rfloor$. For instance use a fixed smooth function increasing from zero to one on $[1,2]$ on each scaled distance to a face. Its product $f$ has $\|Af\|_\infty\le C/r^2$. By symmetry and the bound on $h$,
$$
 |(\sigma-m_*\mathbf1)(f)|=|h(Af)|\le C n^d \epsilon n^2/r^2 .
$$
The omitted sites cost at most $C r n^{d-1}$. These two errors prove (23).
