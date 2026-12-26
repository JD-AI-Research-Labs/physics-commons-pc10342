# Closing the two-sample induction

We prove [(1)](samples.md) by induction on $n$. Assume it for all smaller sides, with $D\ge2$ to be chosen. Consider
$$
 t<Z_n\le2t,\qquad t\ge D/2.
$$
Some dyadic cube $I=a+[0,l)^d$ then has $|\sigma(I)-\sigma'(I)|>b l^d$, with $b=t n^{9\theta} l^{-10\theta}$. Necessarily $l>n^{9/10}$ since otherwise $b\ge1$. This choice of normalization avoids having to bound the number of possible microscopic boundary inputs.

## 1. Product tents and prescriptions

Assume (4) for both samples. Use the [grid lists](grids.md) at a successful scale $M$ with $s=l/M$. Center product tents $f_j$ of radius $s$ at $z_j=a+sj$ for $j\in\{1,\ldots,M-1\}^d$, on the open cubes $B_j=z_j+(-s,s)^d$. Let
$$
 W_j=\frac{\sigma(f_j)-\sigma'(f_j)}{b s^d}.
$$
By (2) we have $|W_j|\le C_0$, since $M^{10\theta}\le 2$. The tents sum to one on the inner box $a+[s,l-s]^d$. What is missed at the boundary of $I$ costs at most $C_0 M^{d-1}b s^d$. Indeed add the omitted tents with at least one center coordinate on the boundary and restrict them to $I$. They complete the product partition of unity, and (2) applies by integrating the superlevel sets in each coordinate separately. Thus for $M_0$ sufficiently large
$$
 \left|\sum_j W_j\right|\ge 3M^d/4 . \tag{14}
$$

For the positive sign, a list member $v$ gives the following two prescriptions at exterior neighbors $y$ of each $B_j$,
$$
 k_y=\left\lfloor u'_y+v(y)-\delta b s^2\right\rfloor,\qquad
 k'_y=\left\lceil u_y-v(y)+\delta b s^2\right\rceil .
$$
Clip each to $[0,K n^2]$ with $K$ from (4) taken integral and prescribe zero at true sinks. At most $2^d\delta M^d$ centers touch one of the exceptional cells in the grid bound, counting a center when it is a vertex of such a cell. At every other center the $2^d$ adjacent cells cover all exterior neighbors of its open cube. Hence $k\le u$, $k'\ge u'$ there with differences at most $2\delta b s^2+1$.

Let $X_j,Y_j$ be the two replayed tent masses with these respective prescriptions, each centered at the stationary mean for that tent on $2s-1$ sites per side and divided by $b s^d$. The means canceled by subtraction are identical. Provided (7) holds for the actual and prescribed inputs, at every nonexceptional center (8) gives
$$
 W_j\le X_j-Y_j+C_1\delta . \tag{15}
$$
This uses $n^{5/4}s^{(d-2)/2}=o(b s^d)$ and $1=o(b s^2)$ as $s>n^{9/10}/H$. For the other sign swap the samples and use $-v$. All constants $C_i$ here and below can be chosen depending only on $d$.

For the probability bounds we take **fixed** cubes, levels, signs, scales and list members, with no restriction on the samples. Conditional on the entire second sample including its stacks, the first prescriptions are fixed. Within each residue class of $j$ modulo three in every coordinate, the variables $X_j$ then use disjoint stacks and are independent. In view of (3) at the smaller side $2s-1$, their conditional means are zero and
$$
 \|X_j\|_p\le C_2 D s^{-\theta}/b
 \le C_3 (D/t) r^{-9\theta},\qquad r=n/l . \tag{16}
$$
Here $M^\theta\le2$. The same facts hold for $Y_j$ conditional on the entire first sample. The two families need not be independent.

## 2. Probability for a given list member

Write $m=M^d$, $q=2\cdot 3^d$. Let $\psi$ be clipping to $[-L,L]$ and put
$$
 T_\pm(x)=\pm\psi(x)+(2L+C_0)\mathbf1_{\{|x|>L\}}.
$$
For $L$ a large fixed number, (16), $t\ge D/2$, the zero mean and a second moment bound give
$$
 \mathbb E T_\pm(X_j)
 \le (2 C_3)^2\big(1/L+(2L+C_0)/L^2\big)
 \le 1/(8q)
$$
conditionally on the opposite sample. Choose $L$ for this bound, also valid for $Y_j$. Choose $\delta$ small enough that $2^d\delta(2L+C_0)+C_1\delta\le1/4$. The positive sign in (14) with (15) then requires
$$
 \sum_j(T_+(X_j)+T_-(Y_j))\ge m/2 . \tag{17}
$$
Indeed when either variable is clipped the two summands together are at least $C_0$. An exceptional center can otherwise cost at most $C_0+2L$.

One of the $q$ sums over a family and a residue class must be at least $m/(2q)$. For each one, conditioning on the opposite sample and using the bounded independent sum inequality gives probability at most $e^{-c_0 m}$. Also, for this to happen at least $c_1 m$ of its variables before clipping must exceed $1/(4q)$ in absolute value, since each transformed variable is at most $3L+C_0$. By (16) and a union bound over subsets the probability of (17) is at most
$$
 q\,2^m\left(\frac{4q C_3 D}{t r^{9\theta}}\right)^{p c_1 m}
$$
when the parenthesis is at most one. Combining the two estimates gives the bound
$$
 C e^{-c_2 m}\left(\frac{C_4 D}{t r^{9\theta}}\right)^{2p}. \tag{18}
$$
Indeed take $C_4>8q C_3$, use the bounded sum estimate for $t r^{9\theta}\le C_4 D$, and use the subset estimate otherwise for sufficiently large $p,M_0$.

## 3. Summing and choosing constants

Fix $\varepsilon<c_2/2$ in (9) and the associated grid constants, then let $p$ be sufficiently large. The cost of the union over both signs, all cubes, scales and list members at this $t$ in (18) is at most
$$
 C e^{-c_3 M_0^d}(C_4 D/t)^{2p}. \tag{19}
$$
There are at most $r^d$ dyadic cubes at side $l$ and the sum over lengths of $r^{d+(d+1)(d+2)-18p\theta}$ is bounded uniformly since $p\theta=100(d+1)^2$. The sum over dyadic scales uses the remaining exponential in $M^d$.

Deterministically $Z_n\le n^\theta$. For $t=2^jD/2$, $j\ge0$, $t<n^\theta$, we also need (4) and all the uses of (7). For each fixed prescription rule above, apply the latter conditionally on the other sample. By (9), all these tests over all levels, cubes, scales and centers number at most a polynomial in $n$ with constants allowed to depend on $p$, since $H$ is fixed. Their total failure probability is at most $C_p e^{-c\sqrt n}$.

For the $p$th moment of $Z_n$ we pay $(D/2)^p$ below the first level, $C_p n^{p\theta} e^{-c\sqrt n}$ on any noise failure, and otherwise sum (19) multiplied by $(2t)^p$. The geometric sum costs at most $D^p C C_5^p e^{-c_3 p^{2d}}$. First fix $p$ large enough to meet all grid conditions and make this last factor at most $1/4$ after removing $D^p$. This is possible since $\log H=O_{d,\delta,\varepsilon}(1+\log p)$ and $\theta=100(d+1)^2/p$. Then take $n_0$ sufficiently large depending on $p,d$ that all estimates apply and the resulting moment is at most $D^p$ for $n\ge n_0$. Finally set $D\ge\max(2,n_0^\theta)$, so the deterministic bound gives (1) at all smaller sizes. This proves (1).
