# Audit of the one-observation likelihood

**Hand proof · 30 December 2026**

[Original mixture](polar-mixture.md) · [Sparse-design theorem](sparse-frames.md) · [Sharp power on the graph design](polar-power.md) · [Independent checks](check_polar.py)

The main risk in the graph lower bound is the jump from cancellation of a fourth-order polynomial to small distance between the actual data laws. Here is a different calculation using orthogonal Gaussian polynomials. It gives the leading constant in the divergence of a whole block and eliminates the operator-norm conditioning from the original construction.

## 1. What must be checked

Use the graph and frame in [Section 1 of the construction](polar-mixture.md). For an odd prime $q$ set
$$
N=q^4,\quad d=(q-1)(q^2+1),\quad h=q^2-q+1 .
$$
The adjacency matrix $A$ has eigenvalues $d,q-1,-h$. The multiplicity of $-h$ is $(d+(N-1)(q-1))/q^2=d$ by the trace. Write $A_-=hP_-$, where $P_-$ is that eigenprojection. By translation invariance $(P_-)_{ii}=d/N$. In particular $P_-\mathbf1=0$.

Let $X$ be the original one-block perturbation in units of $v_0=(a+b)/2$. The edge signs have magnitude $\eta/d$. The diagonal vector has covariance $D=2(\eta/d)^2 A_-$, realized as $D^{1/2}$ times independent signs. Its sum is zero for every draw. Each singleton row contributes half its raw variance to its own coordinate. The two rows on edge $ij$ contribute the sum of their variances divided by $4d$ to each endpoint, and the difference divided by $4d$ to the off-diagonal entry. Thus the raw multipliers $1+2X_{ii}$ and $1\pm2\eta\,\mathrm{sign}(X_{ij})$ are correct.

The off-diagonal part has maximum absolute row sum $\eta$. The diagonal vector has norm at most $\eta\sqrt{2Nh}/d\le3\eta$ for $q\ge3$. For example take
$$
0<\eta\le\min\{1/16,(b-a)/(6(a+b))\}.
$$
Then $\|X\|_{\rm op}\le1/4$ and **every** profile lies in $[a,b]$ after restoring $v_0$. The deterministic off-diagonal mass is $\eta^2N/d$ in normalized units. It is unchanged by subtracting any scalar, and $\|X\|_F^2=O(q)$ deterministically.

## 2. A second derivation of the likelihood expansion

Use $P_0=N(0,I_N)$ and $Q_X$ for the **mixture** of $N(0,I_N+X)$ over the draws of $X$. Write $\ell=dQ_X/dP_0$. For fixed symmetric perturbations $X,Y$ of norm bounded by $\kappa<1$, their individual likelihood ratios have null inner product
$$
\det(I-XY)^{-1/2}.
$$
Indeed, with $B=I+X,C=I+Y$ the precision $B^{-1}+C^{-1}-I$ is bounded below by $(2/(1+\kappa)-1)I$, and
$$
B(B^{-1}+C^{-1}-I)C=C+B-BC=I-XY.
$$
This justifies both the determinant and its positive square root without assuming that $X,Y$ commute. For the mixture take independent draws. For $k$ observations **sharing the covariance** the exponent is $-k/2$ before averaging over the two draws.

### Exact expansion into orthogonal degrees

Let $\operatorname{Sym}$ average over all permutations of the tensor indices. Treat $X$ as a two-slot tensor, with both matrix orientations included. The squared norm of the degree-$2j$ projection of $\ell$ is exactly
$$
b_j=\frac{\binom{2j}{j}}{4^j}
\left\|\operatorname{Sym}\mathbb E X^{\otimes j}\right\|_F^2 .
\tag{1}
$$
Odd Hermite degrees vanish. To verify the normalization, the Gaussian generating function gives
$$
\mathbb E_{Q_X}\exp(t^\top z-\|t\|^2/2)
=\mathbb E_X\exp(t^\top X t/2).
$$
The homogeneous term of degree $2j$ on the right is the contraction of $\operatorname{Sym}\mathbb E X^{\otimes j}$ with $t^{\otimes 2j}$ divided by $2^j j!$. On the left each Hermite moment has denominator the multi-index factorial. Squaring the coefficients in the orthogonal Hermite basis therefore multiplies the tensor norm by $(2j)!/(2^j j!)^2$. The determinant calculation at $Y=X$ and Jensen give square integrability. Completeness gives $\mathbb E_0\ell^2=\sum_{j\ge0}b_j$. For a centrally symmetric prior on $X$, odd $j$ vanish too.

### Controlling all higher degrees

The following argument also covers the new prior in [the power calculation](polar-power.md). Suppose

* $\|X\|_{\rm op}\le\kappa<1$, $\|X\|_F^2\le Cq$ deterministically,
* conditional on an auxiliary mask, $\operatorname{vec}(X)=R\xi$ with independent fair signs $\xi$, and $\|RR^\top\|_F\le Cq^{-5/2}$ uniformly.

With $Y$ independent, the tensor norm before symmetrizing in (1), squared, is $\mathbb E\langle X,Y\rangle_F^j$. Conditional on both masks, $\langle X,Y\rangle_F$ is a bilinear form of independent signs with coefficient $R_X^\top R_Y$ of squared Frobenius norm
$$
\operatorname{tr}(R_X R_X^\top R_Y R_Y^\top)\le C^2q^{-5}.
$$
Two applications of the scalar sign-sum moment bound give $\|\langle X,Y\rangle_F\|_j\le C'j q^{-5/2}$ for $j\ge2$. For detail, condition on the second sign vector, bound the first sum by $C\sqrt j$ times its coefficient norm, then use the triangle inequality in $L^{j/2}$ for the sum of squared coefficients and the scalar bound on each row. This scalar estimate follows by integrating the subgaussian tail from $\cosh x\le e^{x^2/2}$.

For even $4\le j\le q^2$, $b_j\le(C'j q^{-5/2})^j$. The ratio of consecutive majorants, including odd indices for this bound, is at most $C'e(j+1)q^{-5/2}=O(q^{-1/2})$. Their sum is $O(q^{-10})$. To handle the infinite tail choose a fixed $s>1$ with $s\kappa<1$. Applying (1) at $sX$ yields
$$
\sum_{j\ge0}s^{2j} b_j
\le \mathbb E\det(I-s^2 X^2)^{-1/2}
\le \exp\left(\frac{s^2 C q}{2(1-s^2\kappa^2)}\right).
$$
The tail past $q^2$ is thus exponentially small. With $H_4$ here denoting the degree-four part of the likelihood, we have proved
$$
\|\ell-1-H_4\|_{L^2(P_0)}^2=O(q^{-10}),\qquad
\chi^2(Q_X,P_0)=b_2+O(q^{-10}).
\tag{2}
$$
The raw prior satisfies the hypotheses. Its covariance on vectorized entries has a diagonal-sector block $D$ with squared norm $4(\eta/d)^4 d h^2$, one all-ones $2\times2$ block times $(\eta/d)^2$ per edge, and zero elsewhere. Both contributions are $O(q^{-5})$.

## 3. Where the cancellation occurs

More generally take independent mean-zero signed edges of variance $W_{ij}$, with $W_{ii}=0$, and an independent centered diagonal of covariance $D$. Put $C=D+2W$, so that
$$
\mathbb E (t^\top X t)^2=(t^{\circ2})^\top C t^{\circ2}.
$$
Writing $\mathcal H_k$ for scalar probabilists' Hermite polynomials,
$$
\begin{aligned}
H_4(z)&=h_C(z)=\frac18\left(\sum_i C_{ii}\mathcal H_4(z_i)
+2\sum_{i<j}C_{ij}\mathcal H_2(z_i)\mathcal H_2(z_j)\right),\\
b_2&=\mathbb E_0 h_C^2=\frac{\|C\|_F^2+2\sum_i C_{ii}^2}{8}.
\end{aligned}
\tag{3}
$$
The factor two on the diagonal correction follows from $\mathbb E_0\mathcal H_4^2=24$ and $\mathbb E_0\mathcal H_2^2=2$. This independently recovers the determinant contraction $\mathbb E[(\operatorname{tr}XY)^2+2\operatorname{tr}(XYXY)]/8$. The original choice gives $C=2(\eta/d)^2 A_+$, hence
$$
b_2=\frac{\eta^4}{2d^4}
\left[d^2+(N-1-d)(q-1)^2+2N(hd/N)^2\right]
=(2+O(q^{-1}))\eta^4 q^{-6}.
\tag{4}
$$
The diagonal correction is of the same order as the positive spectral energy. Omitting it changes the leading constant. Without the compensating diagonal, $b_2=\eta^4 N/(2d^3)\asymp q^{-5}$ for fixed $\eta>0$. With two centered observations at a common covariance the first term is $2b_2+\mathbb E(\operatorname{tr}XY)^2/4$, so cancellation no longer removes the order $q^{-5}$ signal.

### Checking the original restriction and remainder

The [earlier determinant proof](polar-mixture.md) conditioned each draw separately on an operator-norm event. A fixed sufficiently large multiple of $1/q$ beats the $9^N$ net because the edge quadratic forms have variance proxy at most $2\eta^2/d^2$, giving an exponent of order $q^4$ with arbitrarily large constant. The diagonal variance is at most $2\eta^2h/d^2=O(q^{-4})$. Its union bound costs $N$ and the exponent has order $q^2$. The conditioning preserves simultaneous sign reversal but need not preserve independence of individual entries. In particular exact unconditioned contractions must not be reused as equalities after restriction.

There is a direct check on the **whole** determinant. Before restriction $|\det(I-XY)^{-1/2}|\le\exp(Cq)$ by Cauchy–Schwarz on the two individual likelihoods. Since the excluded draw probability is $O(e^{-c q^2})$, restricting both copies changes the second moment by $O(e^{-c' q^2})$, including the two normalizing factors. This proves (4) with (2) also for the restricted second moment. Furthermore a product of $O(q^6)$ blocks changes in total variation by at most $O(q^6 e^{-c q^2})$. No assumption of exact independence inside the restricted draw is needed.

For comparison, in the earlier expansion let $L=\operatorname{tr}(XY)$, $V=\operatorname{tr}((XY)^2)$ and $T=\operatorname{tr}((XY)^3)$. For every fixed $j$, the expectation of the square of $\operatorname{tr}((XY)^j)$ is at most $\mathbb E L^{2j}$. Indeed each matrix index in the product of the two alternating traces joins an $X$ slot to a $Y$ slot. The result is the inner product of $\mathbb E X^{\otimes 2j}$ with an index permutation of itself. Cauchy–Schwarz proves the assertion. This even gives $\mathbb E V^2=O(q^{-10})$ and $\mathbb E T^2=O(q^{-15})$ before restriction and with exponentially small changes afterwards. The original, looser bounds suffice for an order result.

## 4. Checking all dimensions in the rate lower bound

Let $p=n-r$ be extra rows. With $m=\lfloor c q^6\rfloor$ independent blocks for fixed sufficiently small $c>0$, (2)–(4) give null second moment at most $\exp(C c)$ for the product. Choose $c\le1$ so that the resulting total variation bound $\sqrt{\exp(C c)-1}/2$ is strictly less than $1-\alpha-\beta$. The graph needs $mN$ rank and $mNd$ extra rows, with $d<q^3$. For $L=\min(r^{1/10},p^{1/13})$ sufficiently large, choose an odd prime $L/2<q\le L$ up to integer rounding by Bertrand's postulate. Then the graph fits both budgets and $m\ge c q^6/2$. Identity rows fill unused dimensions and zero rows fill unused observations. Trace centering leaves the edge mass intact, so $rH\ge v_0^2 m\eta^2 N/d\gtrsim\min(r^{7/10},p^{7/13})$ for every draw.

**An independent floor argument.** At all $n\ge r\ge8$, use the identity basis with zero padding. Split $\lfloor r/2\rfloor$ pairs into independent variance multipliers $(1+\tau,1-\tau)$ with a random swap in each pair. The unpaired coordinate, if any, stays at one. Use $\tau=c_0 r^{-1/4}$ with $c_0$ small enough for admissibility. For one pair, two independent swaps give null second moment $\frac12[(1-\tau^2)^{-1}+(1+\tau^2)^{-1}]=(1-\tau^4)^{-1}$. The product stays arbitrarily close to one for sufficiently small $c_0$. Meanwhile $H=2\lfloor r/2\rfloor v_0^2\tau^2/r\asymp r^{-1/2}$ for every draw.

This covers $p=0$, bounded $L$, and all rounding cases. Taking the maximum of the two lower bounds loses at most a factor two compared with their sum. The graph term overtakes the floor at $p=r^{13/14}$ and saturates at $p=r^{13/10}$. No upper bound on $p$ was used. For two independent replicates with arbitrary common mean the [conditional Gaussian mean prior](one-gaussian.md) makes the normalized sum independent $N(0,bI)$ under either prior and leaves precisely one centered difference. This transfer would not apply to two observations with known zero mean.

## 5. Arithmetic and scope

[Exact enumeration](check_polar.py) uses a four-cycle with diagonal alternating $\pm1$ up to a global sign. Each edge is zero with probability $10/16$ and $\pm2$ with probability $3/16$ each. For $I+tX$ near $t=0$, the coefficients of $t^4,t^8,t^{12}$ in chi-square divergence are $6,331/2,108083/8$. The check derives them both from monomial counts in the Hermite generating function and from the compound matrices of each draw in the determinant formula. It repeats after imposing $\|X\|_{\rm op}\le3$, retaining 82 of 162 configurations with probability $7031/8192$. The first coefficient changes to $207383811/49434961$. This deliberate non-negligible restriction tests both normalization and the danger of moving the unconditional identity through conditioning.

This is an audit of the statistical construction. Gaussian likelihood integration is standard in [covariance testing](https://arxiv.org/abs/1205.4219), and orthogonal likelihood expansions are standard in [low-degree testing](https://arxiv.org/abs/1907.11636). The graph, its spectrum and the weighted cube argument have prior sources listed in [the original proof](polar-mixture.md) and [the upper bound](pair-sphericity.md). The [power calculation](polar-power.md) optimizes the finite-block diagonal choice and checks it against a test on the same design. This does not close the gap for unrestricted designs.
