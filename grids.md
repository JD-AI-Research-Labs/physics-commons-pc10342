# Local approximation of the difference of two potentials

Use [the notation for two samples](samples.md). Fix $\delta,\varepsilon\in(0,1)$ depending only on the dimension. Let $I=a+[0,l)^d$ be a dyadic cube of side $l>n^{9/10}$ and set
$$
 r=n/l,\quad B_0=t n^{9\theta},\quad b=B_0 l^{-10\theta},\qquad t\ge1 .
$$
Let $M_0$ be the smallest power of two at least $p^2$. We use the scales $M=M_0,2M_0,\ldots,2^{J_0}M_0=H$, with $J_0$ depending only on $d,\delta,\varepsilon$. Take $p$ sufficiently large depending on those choices, then $n$ sufficiently large depending on $p$. At a scale $M$ put $s=l/M$, an integer. Divide $a+[0,l]^d$ into $M^d$ closed cells of side $s$.

At each scale there is a deterministic list of real functions on the lattice points of this cube with size at most
$$
 C_{d,\delta,\varepsilon} r^{(d+1)(d+2)} e^{\varepsilon M^d}. \tag{9}
$$
If $Z_n\le 2t$ and (4) holds for both samples, then for at least one scale a member $v$ approximates $u-u'$ to within $\delta b s^2$ **everywhere** on all but at most $\delta M^d$ cells. Values at host sinks are zero for the jump counts.

The low-frequency approximation uses ideas from [Titov, PC-12562, §3](https://github.com/DTitovAI/physics-commons-research/blob/e1b124ffec3a896e39c252a8ded274fafcdafd11/pc-12562-shrinking-band/proof.md). Here the source is the difference of the two stationary samples. Its local averages are controlled by the discrepancy level under investigation. Subtraction of a quadratic polynomial will give an energy bound independent of the size ratio $r$.

## 1. Heat estimates

Extend $F=\sigma'-\sigma$ by odd reflections in the faces at coordinates 0 and $n+1$, putting zero there. This gives a periodic mean-zero function on $\mathbb Z^d$. Write $T_v=\exp(-v A)$ now with the free nearest-neighbor operator. By symmetry
$$
 h=\int_0^\infty T_v F\,dv
$$
agrees with $G F$ on the host. Write $\nabla^j$ for any product of $j$ unit forward differences. On $Z_n\le 2t$, for $0\le j\le 3$,
$$
 \|\nabla^j T_vF\|_\infty\le
 \begin{cases}
 C B_0(1+v)^{-j/2-5\theta},&v\le n^2,\\
 C B_0 n^{-j-10\theta}e^{-cv/n^2},&v\ge n^2 .
 \end{cases} \tag{10}
$$

To justify this, for $1\le R\le n$ each rectangular box of sides at most $R$ has sum of $F$ bounded by $C B_0 R^{d-10\theta}$ by (2), after splitting at reflection faces. The convolution kernel $K_v$ of $T_v$ for $v\ge1$ satisfies, for any fixed $j,L$,
$$
 |\nabla^j K_v(y)|\le C_{j,L} v^{-(d+j)/2}(1+|y|/\sqrt v)^{-L}.
$$
Indeed the Fourier multiplier on $[-\pi,\pi]^d$ is
$\exp(-v\sum_i(1-\cos t_i)/d)$ times $j$ factors of the form $e^{it_i}-1$. The integral of its absolute value is at most $C v^{-(d+j)/2}$ by the Gaussian bound. Differentiating $L$ times in one coordinate increases that integral bound by a factor $C_L v^{L/2}$. To see this, undifferentiated factors contribute $O(|t|)$, first derivatives of the exponent contribute $O(v|t|)$, higher ones $O(v)$, and one integrates with $t$ scaled by $v^{-1/2}$. Integrate by parts in a coordinate maximizing $|y_i|$.

Partition the lattice into boxes of side $\lfloor\sqrt v\rfloor$. Sum by parts once in each coordinate on each box. The corner, face and interior terms involving $k$ further kernel differences use at most $C v^{k/2}$ values there, each multiplied by a partial rectangular sum of $F$. The displayed kernel estimate with $L>d$ is summable over these boxes after extracting the common powers of $v$. This gives the first line of (10), using the trivial bound for $v<1$. For the second, apply the first at $v=n^2/2$, then use Fourier series on the period $2(n+1)$. The zero mode vanishes, each coefficient is bounded by the sup norm at that earlier time, and the sum of the remaining heat multipliers is at most $\sum_{k\in\mathbb Z^d\setminus\{0\}}e^{-c v |k|^2/n^2}\le C e^{-c'v/n^2}$. Here frequencies on the finite torus use centered representatives.

## 2. A local energy bound

Split $h=U+V$ at heat time $l^2$, with $U$ the earlier part. By (10)
$$
 \|\nabla^j U\|_\infty\le C b l^{2-j}\ (j=0,1),\qquad
 \|\nabla^3 V\|_\infty\le C b/l,\qquad
 \|h\|_\infty\le C B_0 n^{2-10\theta}. \tag{11}
$$
Let $P_2$ be the polynomial of total degree at most two matching $V$ and its first and second forward differences at $a$. Such a polynomial exists by using the basis $\prod_i\binom{x_i-a_i}{\alpha_i}$ for $|\alpha|\le2$. Telescoping differences on $a+[-3l,3l]^d$ gives
$$
 |\nabla^j(V-P_2)|\le C b l^{2-j} \quad (0\le j\le2).
$$
Hence on that box $|P_2|\le C b l^2 r^2$ at lattice points. In coordinates $(x-a)/l$, the coefficients of $P_2/(b l^2)$ are bounded by $C r^2$ by interpolation at fixed integer nodes.

Take a constant $K_0>1$ and let $v_0=(l/(K_0 H))^2$. We will take $K_0$ sufficiently large depending on $d,\delta$, before $J_0,p$ are finalized. For all sufficiently large $p$ we have $(K_0 H)^{10\theta}\le 2$. Put $\widetilde h=T_{v_0} h$. By (10),
$$
 \|\widetilde h-h\|_\infty\le C b l^2/(K_0 H)^2,\qquad
 \|A\widetilde h\|_\infty=\|T_{v_0} F\|_\infty\le C b .
$$
The bounds on the early part and its first differences in (11) also hold when the integral starts at $v_0$.

Multiply $\widetilde h-P_2$ by a smooth cutoff equal to one on $a+[0,l]^d$, zero outside $a+[-2l,2l]^d$, with differences of orders one and two bounded by $C/l$ and $C/l^2$. Divide by $b l^2$ and periodize on a torus of side $8l$. The resulting $w$ satisfies
$$
 \|w\|_\infty+\|l^2 A w\|_\infty\le C . \tag{12}
$$
Indeed the cutoff error uses only the zeroth and first differences of $\widetilde h-P_2$. For the second term we also need $|A P_2|\le C b$. This follows from $A V=T_{l^2}F$, (10) and the second difference estimate on $V-P_2$. The constant in (12) is independent of $J_0,K_0,p$ subject to the stated scale condition.

## 3. Uniform control on most cells

Write $a_k$ for the Fourier coefficients of $w$ in the basis $\exp(2\pi i k\cdot(x-a)/(8l))$ using normalized counting measure and centered frequencies. By (12) and the eigenvalue bound for $A$,
$$
 \sum_k(1+|k|)^4 |a_k|^2\le C .
$$
For a trigonometric sum $g$ on the same frequencies with coefficients $c_k$, let $D_M(g)^2$ be the mean of the squared suprema on the $M^d$ cells. Then
$$
 D_M(g)^2\le C \sum_k (1+|k|/M)^{2d}|c_k|^2 . \tag{13}
$$
Use the continuous trigonometric interpolation on the torus. On a segment of length $s$ the squared maximum is bounded by $2s^{-1}\int|g|^2+2s\int|g'|^2$. Apply this in each coordinate, sum the cell integrals and use Fourier orthogonality for each mixed derivative. The torus has only $8^d$ times the volume of the tested region.

At scale $M$ smooth $w$ by $T_{\beta s^2}$ on the torus. The sup norm error on lattice points is at most $C\beta/M^2$ by (12) and contraction. Fix a large integer $J$. For the smoothed sum $R_M$ on frequencies $|k|>M/J$, (13) yields
$$
 \sum_M M^4 D_M(R_M)^2
 \le C\sum_{k\ne0}|k|^4 |a_k|^2
  \sum_{M<J|k|} (M/|k|)^4(1+|k|/M)^{2d}
                            e^{-c\beta |k|^2/M^2}
 \le C_{\beta,J,d}.
$$
The inner series is bounded uniformly in $k$ by splitting the dyadic scales above and below $|k|$.

The retained coefficients are in an ellipsoid with axes $C/(1+|k|)^2$, allowing two real coordinates per mode. A Euclidean net of radius $\alpha/M^2$ has log size at most
$$
 C\sum_{|k|\le M/J}\log\big(C(1+M^2/(\alpha(1+|k|)^2))\big)
 \le C (M/J)^d (1+\log(J^2/\alpha))
$$
for $M\ge J$. For the first bound, pack disjoint half-radius balls around a maximal separated set, enlarging the ellipsoid axes to twice the old axes plus twice the radius. The second follows by summing dyadic frequency shells. The error in $D_M$ is at most $C\alpha/M^2$ by (13). Take real parts when evaluating the lists. Quantize the coefficients of $P_2/(b l^2)$ to within $\alpha/M^2$, costing at most $(C r^2 M^2/\alpha)^{(d+1)(d+2)/2}$ choices.

Choose $\alpha,\beta$ small and $K_0$ large depending on $d,\delta$, so the total errors from smoothing, net approximation and polynomial quantization in $D_M$ are at most $\delta^{3/2}/(4M^2)$ in normalized units on the lattice. Choose $J$ large enough to put the ellipsoid net cost below $\varepsilon M^d/2$ on the log scale. Then take $J_0$ sufficiently large that on at least one scale the discarded sum has $D_M$ at most $\delta^{3/2}/(4M^2)$. These choices precede $p$, which can now make $(K_0 H)^{10\theta}\le2$ and absorb the polynomial factors in $M$ in (9).

Restore the polynomial and multiply by $b l^2$. By (4), the error between $h$ and $u-u'$ is at most $2n^{7/4}$, which is $o(b s^2)$ since $b\ge n^{-\theta}$, $l>n^{9/10}$, $H$ is fixed independently of $n$ and $\theta<1/100$. Counting cells whose supremum exceeds $\delta b s^2$ proves the assertion after (9).
