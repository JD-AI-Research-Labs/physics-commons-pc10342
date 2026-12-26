# Locating the mean at a power rate

Write $m_n=\mathbb E_{\pi_n}|\sigma|/n^d$. We prove that for some $m_*$, with $\kappa=\theta/8$,
$$
 |m_n-m_*|\le C n^{-\kappa},\qquad
 \max_{J\subseteq Q_n}\big|\mathbb E_{\pi_n}\sigma(J)-m_* |J|\big|
 \le C n^{d-\kappa}. \tag{20}
$$
The maximum is over rectangular boxes. The [identification argument](threshold.md) proves $m_*=\rho_c(d,\lambda)$. All constants can depend on $d$ and the fixed parameters from [the induction](induction.md).

## 1. Deterministic brackets

Define $\bar u_n=G(\mathbf1-\mathbb E_{\pi_n}\sigma)$. From [(1)](samples.md), [(10)–(11)](grids.md) and Jensen's inequality,
$$
 \left\|\|G(\mathbf1-\sigma)-\bar u_n\|_\infty\right\|_p
 \le C n^{2-\theta}. \tag{21}
$$
Indeed, the bound on $h$ in (11) applies with $t=Z_n+1$. Thus (4) and Markov's inequality give
$$
 \Pr(\|u-\bar u_n\|_\infty>2 n^{2-\theta/2})
 \le C n^{-p\theta/2}.
$$
For each product tent of radius $s=\lfloor n^{1-\kappa}\rfloor$ whose open cube lies in $Q_n$, prescribe the two deterministic arrays $\bar u_n\pm 2n^{2-\theta/2}$ rounded outwards at exterior neighbors. Clip at zero and use zero at true sinks. They are bounded by $C n^2$. Except on the indicated small event, they bracket the true counts to within $5n^{2-\theta/2}$.

Write $\mu_s$ for the stationary mean of the same tent on its own cube, divided by $s^d$. This does not depend on the center. Comparing both ways by (8) and using the stationary law of each fixed replay gives
$$
 |s^{-d}\mathbb E_{\pi_n}\sigma(f_z)-\mu_s|
 \le C\big(n^{2-\theta/2}/s^2+n^{5/4}s^{-(d+2)/2}
                       +n^{-p\theta/2}\big)
 \le C n^{-2\kappa}. \tag{22}
$$
On failure we use the deterministic bound of one for normalized masses. The same proof holds in every host $Q_N$ of side $n\le N\le 2n$, **keeping the same $s$**. It compares all their expected profiles to a common scalar.

## 2. A common limit

Fill a rectangular box $J$ in any of these hosts with the tents centered on $s\mathbb Z^d$ whose entire supports lie inside $J$. Their sum is bounded by one and equals one except in a strip of width $2s$ at the boundary, of size at most $C n^{d-1}s$. Consequently
$$
 \big|\mathbb E_{\pi_N}\sigma(J)-\mu_s |J|\big|\le C n^{d-\kappa}
$$
by (22). Applying this to each full host gives $|m_n-m_N|\le C n^{-\kappa}$ for $n\le N\le 2n$. Telescoping over doublings and a final ratio of at most two proves that $m_n$ is Cauchy with error $C n^{-\kappa}$, and the same comparison gives both assertions in (20). In particular (3) and (20) already give a power bound for the $p$th mean deviation in the question once $m_*$ is identified.
