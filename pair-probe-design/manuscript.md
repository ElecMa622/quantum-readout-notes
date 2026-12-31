# Optimal Experimental Design with Pairwise Quantum Probes in Fixed-Excitation Subspaces

**固定激发数子空间中成对量子探针的最优实验设计**

Research manuscript · 31 December 2026 · Draft for technical review

**中文摘要**　考虑每次只能返回一个二元结果的未知量子效应。制备端可以改变配对方式，所有探针均严格保持激发数，纠缠深度至多二。本文将加权设计矩阵的条件数优化归约为有限线性规划。对于半填充体系，给出只使用两种配对数量的解析最优设计及对偶证书。最优条件数平方与扇区维数的比值趋于 $2\sqrt2$。这一常数衡量全重建的最坏线性方向，不能直接用作特定设备验收的试次倍数。

## Abstract

A binary detector on a fixed-excitation sector is specified by one unknown effect. We ask how well its full response can be conditioned when each probe has entanglement depth at most two and the pairing may change between trials. Symmetrization reduces the continuous design problem to a distribution over the number of balanced pairs. We compute the spectrum of the resulting frame using distance matrices on subsets. At half filling we exhibit an optimal design supported on the two largest possible pair counts and a matching dual certificate. Its squared condition number divided by the sector dimension converges to $2\sqrt2$. We give an exact arithmetic implementation and distinguish this full-reconstruction criterion from the cost of a prescribed binary decision.

## 1. Motivation and related work

Number conservation prevents single-site superpositions within a fixed sector. A single layer of pair operations can instead create coherences while respecting the constraint. Hearth et al. [1] established informational completeness and analyzed the spectrum of a number-conserving randomized measurement protocol. Xiao et al. [2] studied condition-number and error criteria for detector tomography. The present optimization combines a preparation constraint with one binary outcome per chosen input. Our variable is the distribution of the probes themselves. A device that reports every bit of a randomized measurement can supply different information per shot.

We focus on the weighted design matrix, assuming equal cost for all preparations, known relative phases, arbitrary pair connectivity and independent trials. We do not optimize the number of distinct settings, the trace of the inverse frame, or the cost of switching settings. No priority claim is made concerning the individual symmetry or spectral tools.

## 2. Model and main result

Let $\mathcal H_{n,k}$ have basis $|S\rangle$ for the $k$-subsets of $[n]$, and let $d=\binom nk$. By complement symmetry take $1\le k\le n/2$. On input $\rho$, one observes a Bernoulli variable of mean $\operatorname{Tr}(E\rho)$, with $0\le E\le I$. The allowed preparations are convex mixtures of pure products over blocks of size at most two, supported in $\mathcal H_{n,k}$. For a distribution on labeled probes define the frame on the real space of Hermitian matrices with the Hilbert–Schmidt inner product by

$$
 G=\mathbb E|\rho)(\rho|,\qquad M=dG,\qquad
 \kappa^2=\lambda_{\max}(G)/\lambda_{\min}(G).
$$

We assign infinite condition number to singular designs. Thus $\kappa$ is the condition number of the probability-weighted analysis matrix. An $r$-pair design uniformly permutes the sites of $r$ disjoint balanced states $(|10\rangle+e^{i\theta}|01\rangle)/\sqrt2$, $k-r$ occupied singletons and $n-k-r$ empty singletons. The phases are independent and uniform over fourth roots of unity.

**Theorem 1.** For $n=2k$, define $H,\beta,z$ by the table.

| Case | $H$ | $\beta$ | $z$ |
|---|---|---|---|
| $k$ even | $k/2$ | $1$ | $1$ |
| $k\equiv1\pmod4$ | $(k+1)/2$ | $2$ | $H/(H+1)$ |
| $k\equiv3\pmod4$ | $(k-1)/2$ | $2/(H+2)$ | $(H+2)/(H+1)$ |

An optimal design places weights $k/(k+\beta)$ and $\beta/(k+\beta)$ on $r=k-1,k$, respectively. Its value is

$$
 \boxed{\kappa_*^2=2^k\left[z\binom{k}{H}+\binom{k}{H-1}\right].}
$$

The statement is existential and does not assert uniqueness.

## 3. Reduction and block spectrum

**Lemma 1.** Optimizing over distributions on $r=0,\ldots,k$ attains the unrestricted optimum within the stated probe class.

*Proof.* Every normalized probe gives Rayleigh quotient $1/d$ along $I/\sqrt d$. Splitting a mixture into labeled pure components adds a positive semidefinite covariance to $G$. Permutation and local phase averaging preserve or increase the least eigenvalue. The average state is then $I/d$, so $\mathbb E(\operatorname{Tr}\rho X)^2\le\operatorname{Tr}(X^2)/d$. The upper eigenvalue reaches its universal lower bound.

Within a pure product the block number variances sum to zero. Hence each block has definite occupation. On a nontrivial pair let the two occupation probabilities be $p,1-p$. After phase and swap averaging, diagonal squares have mean $1/2-p(1-p)$, and the diagonal cross product and squared coherence have mean $p(1-p)$. This second moment equals a balanced pair with weight $4p(1-p)$ and a uniformly chosen basis endpoint otherwise. Independent substitution on each block followed by random permutation yields a distribution on $r$. Fourth roots annihilate every unwanted phase exponent of magnitude one or two. ∎

Write $a=k-\ell$, $b=n-k-\ell$, where $\ell=|S\setminus T|$. Binomial coefficients outside their range are zero. In complex matrix-unit coordinates, phase averaging retains identical ordered differences $(S\setminus T,T\setminus S)$. The remaining indices are $a$-subsets of $a+b$ sites. Let $A_s$ join two such subsets differing by $s$ exchanges.

**Lemma 2.** An $r$-pair block of $M$ vanishes for $r<\ell$. Otherwise it equals

$$
 \frac{\binom r\ell}{2^r\binom k\ell\binom{n-k}\ell}
 \sum_{s=0}^{r-\ell}
 \frac{\binom{r-\ell}s}{\binom as\binom bs} A_s .
$$

*Proof.* The squared matrix-unit mass at exchange distance $\ell$ is $\binom r\ell/2^r$. There are $d\binom k\ell\binom{n-k}\ell$ ordered positions. Conditional on one occurring, the same ordered difference can be preserved by flipping $s$ of the other $r-\ell$ pairs. The resulting terms carry the same phase. Uniform permutations distribute these partners over $\binom as\binom bs$ neighbors. Multiplication by $d$ gives the formula. ∎

For $0\le j\le a$, the eigenvalue of $A_s$ is

$$
 \theta_s(j)=[x^s](1-x)^j\sum_i\binom{a-j}i\binom{b-j}i x^i .
$$

Here is one derivation. Let $U_t$ be the incidence matrix of $t$-subsets contained in $a$-subsets. The distance-$s$ entries of $U_t U_t^*$ equal $\binom{a-s}t$, so these matrices span the distance algebra by triangularity. On the subset lattice let $R$ add one element and $D=R^*$. Direct counting gives $DR-RD=(a+b-2h)I$ on level $h$. Consequently $DR^u v=u(a+b-2j-u+1)R^{u-1}v$ for $Dv=0$ on level $j$. Since $U_t=R^{a-t}/(a-t)!$ on level $t$, each distance matrix acts as a scalar on $R^{a-j}\ker D_j$. These subspaces exhaust level $a$ by the orthogonal splitting into the range of $R$ and kernel of $D$ at each level. Injectivity below the middle follows from the commutator. To evaluate the scalar use the product of $j$ occupancy differences on disjoint pairs, a lifted kernel vector. At a subset containing exactly the first element of each pair, an exchange of the chosen endpoint contributes $-x$, and the free sites contribute the remaining two binomial factors.

The global multiplicity is
$\binom n\ell\binom{n-\ell}\ell[\binom{a+b}j-\binom{a+b}{j-1}]$.
Conjugate blocks already account for both real Hermitian coordinates. Substituting $\theta_s(j)$ for $A_s$ gives an array $L_{\ell j,r}$. Its minimum after mixing is maximized by a finite linear program. Every block is positive definite for $r=\ell$, so mixing all counts yields full rank.

## 4. Proof of Theorem 1

At half filling put $r=k-h$, index rows by $a,j$, and write $L_{a,j;h}$ for the corresponding eigenvalue. Lemma 2 simplifies to

$$
 2^k L_{a,j;h}=
 \frac{\sum_s \theta_s(j)\binom{a-s}h/\binom as}
 {\binom ka\binom kh/2^h}.
$$

### 4.1. Primal bound

Define $P_j(t)=\sum_s\theta_s(j)t^s(1-t)^{a-s}$. The generating function gives

$$
 P_j(t)=(1-2t)^j\sum_i\binom{a-j}i^2 t^i(1-t)^{a-j-i}.
$$

For the proposed mixture the eigenvalue multiplied by $2^k\binom ka(k+\beta)$ is

$$
 (a+1)\int_0^1 [a+\beta+(a+2)(1-2t)]P_j(t)\,dt.
$$

Indeed the beta integral supplies $1/\binom as$ and the linear weight integrates to $\beta+2(a-s)$ relative to the unweighted term. The sum following $(1-2t)^j$ is symmetric about $1/2$ and at least one by the binomial theorem. For even $j$ the integral including its prefactor is at least $(a+1)(a+\beta)/(j+1)$. For odd $j$ the bound is $(a+1)(a+2)/(j+2)$. Since $0<\beta\le2$, the minimum for each $a$ is attained at $j=a$, with value $a+c_a$, where $c_a=\beta$ for even $a$ and 1 otherwise.

It remains to minimize $f(a)=(a+c_a)/\binom ka$. Substitution gives $f(H)=f(H-1)$. For $0\le a\le k-2$, the sign of $f(a+2)-f(a)$ is the sign of

$$
 (a+1)(a+2)(a+2+c_a)/(a+c_a)-(k-a)(k-a-1).
$$

For $a\ge H$ this is nonnegative. At $H-1$ only $k=2H+1$ needs the extra inequality $c_a\le1$, which holds. For $1\le a\le H-2$ and $k-a\ge a+4$, the left product is at most $(a+1)(a+2)^2/a\le(a+4)(a+3)$. In the one remaining case $k=2H-1,\ a=H-2$, $a$ is odd and the difference is zero. At $a=0,\ H\ge2$, $\beta\binom k2\ge2+\beta$ follows from the table. For $H=1$ direct substitution covers $k=1,2,3$. Thus the minimum is at the stated adjacent rows. With $Z=z\binom kH+\binom k{H-1}$, substitution gives $f(H)=(k+\beta)/Z$.

### 4.2. Dual bound

Weight the two rows $(H,H),(H-1,H-1)$ in proportion to $z\binom kH,\binom k{H-1}$. For $j=a$ write
$S(a,h)=\sum_{s=0}^{a-h}(-1)^s\binom{a-s}h$.
It is nonnegative and $S(H,h)+S(H-1,h)=\binom Hh$. The weighted average in every column is at most $1/(2^kZ)$ precisely when

$$
 2^h[\binom Hh+(z-1)S(H,h)]\le\binom kh .
$$

Direct substitution gives equality for $h=0,1$. For $k=2H$, use $2^h\binom Hh\le\binom{2H}h$. For $k=2H-1$, $H$ is odd. At $h=2\le H$, $S(H,2)=(H^2-1)/4$ gives equality. At $h=3\le H$, $2^h\binom Hh/\binom kh=4H(H-2)/[(2H-1)(2H-3)]<1$, and the ratio decreases thereafter. For $k=2H+1$, use $S\le\binom Hh$ and $z2^h\binom Hh/\binom kh\le1$ at $h=2\le H$ and then monotonicity. Columns with $h>H$ vanish on both rows. This dual upper bound on the smallest eigenvalue matches the primal construction. ∎

## 5. Interpretation and reproducibility

Stirling's formula gives $\kappa_*^2/\binom{2k}k\to2\sqrt2$. For unrestricted pure states the Haar frame has eigenvalue one on the identity and $1/(d+1)$ on traceless directions after scaling by $d$. The latter is optimal by the frame trace and the fixed identity Rayleigh quotient. At $E=I/2$ the one-shot Fisher information is $4G$. Thus the spectral comparison concerns the worst local linear direction, without implying the same ratio for a specified test or a global biased estimator.

| $k$ | Probability of $k-1$ pairs | $\kappa_*^2$ |
|---:|---:|---:|
| 1 | 1/3 | 3 |
| 2 | 2/3 | 12 |
| 3 | 9/11 | 44 |
| 4 | 4/5 | 160 |
| 5 | 5/7 | 560 |
| 7 | 35/37 | 8,288 |
| 10 | 10/11 | 473,088 |

The accompanying certificate.py extracts polynomial coefficients, checks every primal row and dual column in rational arithmetic and writes certificate.csv for $1\le k\le50$. These are combinatorial computations, not simulations of 100 physical qubits. The proof covers arbitrary $k$. Open design questions include connectivity restrictions and unequal preparation cost. A detector with a restricted response model may require a different objective.

## References

1. S. N. Hearth, M. O. Flynn, A. Chandran and C. R. Laumann. [Efficient Local Classical Shadow Tomography with Number Conservation](https://arxiv.org/abs/2311.09291).
2. S. Xiao, Y. Wang, D. Dong and J. Zhang. [Optimal and two-step adaptive quantum detector tomography](https://arxiv.org/abs/2106.09255).
