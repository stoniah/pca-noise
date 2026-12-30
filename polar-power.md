# Sharp power for one vector on the polar graph design

**Hand proof · 30 December 2026**

[Likelihood audit](polar-audit.md) · [Graph and frame](polar-mixture.md) · [Worst-design rates](sparse-frames.md) · [Test implementation](polar_power.py) · [Checks](check_polar.py)

An independent test of the diagonal cancellation is to ask whether a statistic can attain the power bound predicted by that very likelihood. On the repeated graph design it can. The matching test uses a small **negative** spectral part in the quartic weight, while the quadratic form governing the nuisance diagonal stays positive semidefinite. The variance ceiling also affects the answer. Randomly using only a fraction of the allowed edges lets an adversary raise the common noise level.

## 1. Experiment and result

Use $m$ disjoint copies of the [elliptic affine polar frame](polar-mixture.md). For an odd prime $q$, let
$$
N=q^4,\qquad d=(q-1)(q^2+1),\qquad h=q^2-q+1.
$$
Each graph has $N$ vertices and degree $d$. In each block use one row $e_i/\sqrt2$ per vertex and the two rows $(e_i\pm e_j)/(2\sqrt d)$ per edge. There is no padding. Then $r=mN$, $n=mN(1+d)$, and the basis $U$ satisfies $U^\top U=I_r$.

Observe one $x\sim N(0,\Sigma)$ with $\Sigma=U^\top\operatorname{diag}(v)U$ and $0<a\le v_i\le b$, $a<b$. Write
$$
\lambda=\operatorname{tr}(\Sigma)/r,\qquad
H=\|\Sigma-\lambda I\|_F^2/r,\qquad w=(b-a)/4 .
$$
The null is $H=0$ at any allowed scale. For fixed $t>0$, let $\mathcal P_q(t)$ be the supremum over tests with size at most $\alpha\in(0,1)$ of their infimum power over **all** profiles with $H\ge t/d$ in this design.

**Theorem.** As $q$ grows through odd primes and $m/q^6\to c\in(0,\infty)$,
$$
\lim \mathcal P_q(t)=
\begin{cases}
\displaystyle\Phi\left(\Phi^{-1}(\alpha)+
\frac{\sqrt{2c}\,t}{(b-t/w)^2}\right),&0<t\le w^2,\\
1,&t>w^2.
\end{cases}
\tag{1}
$$
Here $\Phi$ is the standard normal CDF. The same holds for two independent Gaussian observations with the same arbitrary unknown mean and covariance. The separation is in mean squared eigenvalue deviation. The scale $1/d$ has order $r^{-3/10}$ on this sequence.

The power jump is pointwise in fixed $t$. At $t=w^2$ the off-diagonal entries can still supply the entire required mass. At any strictly larger fixed value the diagonal must contribute on a scale detected with probability tending to one. A [separate boundary audit](polar-boundary.md) proposes the transition on the finer $r^{-1/2}$ scale for this design. In its notation $z=q^5(H_0/w^2-1/d)$, the test below can miss the increase for fixed $z>2$. Its fixed-$t$ conclusion is unchanged. The sharp constant over other designs remains open.

## 2. The quartic weight and its dual interpretation

For any symmetric weight $C$, put $K_C=C+2\operatorname{diag}(\operatorname{diag}C)$, adding twice the diagonal as a matrix. Define
$$
h_C(z)=\frac18\left[y^\top C y-4(\operatorname{diag}C)^\top y-2\operatorname{tr} C\right],
\qquad y=z^{\circ2}-\mathbf1 .
$$
For $z\sim N(0,I+E)$ and $u=\operatorname{diag} E$, Gaussian moments give
$$
\mathbb E_E h_C=\frac18\left(u^\top K_Cu+2\sum_{i\ne j}C_{ij}E_{ij}^2\right),
\qquad
\operatorname{Var}_0 h_C=\frac18\langle C,K_C\rangle.
\tag{2}
$$
These are the mean in the [quartic test](pair-sphericity.md) and the norm of the fourth chaos in the [audit](polar-audit.md). Neither identity needs $C$ positive semidefinite.

In one block let $A$ be the adjacency matrix and $P_-$ its negative spectral projection. The negative eigenvalue is $-h$, of multiplicity $d$. Put
$$
\theta=\frac N{N+2d},\qquad D=\frac{2\theta h}{d^2}P_-,\qquad
C=\frac{2}{d^2}A+D .
\tag{3}
$$
The older mixture used $\theta=1$. The adjustment here gives exact complementary slackness at finite $q$. Indeed $C$ has constant diagonal $2\theta h/(Nd)$, so $K_C P_-=0$ by $1-\theta=2\theta d/N$. On the other two eigenspaces $K_C$ is positive. Since the other eigenvalues of $A$ are $q-1$ and $d$,
$$
P_-=\frac{(q-1)I-A+(d-q+1)\mathbf1\mathbf1^\top/N}{q^2}.
$$
On every edge $C_{ij}$ equals
$$
e=\frac{2}{d^2}\left(1-\frac{\theta h^2}{N}\right)
\sim8q^{-7}.
$$
In particular $e>0$. Using $K_CD=0$ in (2) gives the null variance
$$
v_q=\frac{\langle C,K_C\rangle}{8}=\frac{N e}{4d}\sim 2q^{-6}.
\tag{4}
$$
The operator norms of $C,K_C$ are $O(q^{-3})$.

**Why this verifies the cancellation.** Consider any mixture of covariance perturbations $X$ on this graph, with mean total ordered off-diagonal square mass $\tau N/d$ and square-integrable likelihood. By (2) its mean of $h_C$ is at least $\tau v_q$, regardless of the diagonals. Since $h_C$ is pure degree four, the squared norm of the likelihood's degree-four part is at least $\tau^2 v_q$ by Cauchy–Schwarz. This is attained by independent signed edges of variance $\tau/d^2$ and an independent centered diagonal of covariance $\tau D$ whenever the draws are admissible. Their degree-four term is precisely $\tau h_C$ by [equation (3) of the audit](polar-audit.md). In particular no other prior with that edge mass can lower the fourth-order evidence, even by coupling the diagonal to the edges.

## 3. Upper bound on attainable power from a mixture

Fix $0<t\le w^2$. If an edge uses raw variances $v_+,v_-$, its covariance entry is $(v_+-v_-)/(4d)$ and has magnitude at most $w/d$. Moreover
$$
b-\Sigma_{ii}\ge\sum_{j\sim i}|\Sigma_{ij}|,\qquad
b-\lambda\ge\frac d w H_{\rm off},\qquad
H_{\rm off}=\frac1r\sum_{i\ne j}\Sigma_{ij}^2.
\tag{5}
$$
For the first inequality use $(b-v_+)+(b-v_-)\ge|v_+-v_-|$ and the nonnegative singleton deficit. The second follows by summing and using the entry bound. Equality in the absolute-value to square comparison favors edges either zero or at the cap.

### Independent prior before the feasibility check

Take
$$
t_q=\min\{w^2,t+w^2/q\},\quad
\delta=wq^{-1/2},\quad
\lambda_q=b-t_q/w-2\delta,\quad \tau_q=t_q/\lambda_q^2 .
$$
For large $q$, $\lambda_q\in(a,b)$. Use the scalar null $\lambda_q I$ and independent blocks with physical covariance $\lambda_q(I+X)$ under the mixture.

* Activate each edge independently with probability $t_q/w^2$. On an active edge set $X_{ij}=X_{ji}$ to an independent fair sign times $w/(d\lambda_q)$. All other off-diagonals vanish.
* Take $\operatorname{diag}X=\sqrt{\tau_q} D^{1/2}\xi$ with independent fair signs $\xi$ separate from the edges. This has zero sum since $P_-\mathbf1=0$. Every draw has mean eigenvalue $\lambda_q$.

Before any restrictions this defines a Gaussian mixture. The operator norm of $X$ is at most
$$
\frac{w}{\lambda_q}+\sqrt{\tau_q}\frac{\sqrt{2N\theta h}}{d}.
$$
Its limit superior is at most $(1+\sqrt2)/3<1$, since $w/(b-w)<1/3$. Its squared Frobenius norm is $O(q)$. Conditional on the edge mask the vectorized covariance of the sign series has squared Frobenius norm $O(q^{-5})$ by counting at most $Nd/2$ edge blocks and using the rank-$d$ diagonal covariance in (3). Thus [the full likelihood bound](polar-audit.md) applies, including for masks with unlikely degrees.

### Realizing the prior within the raw variance box

On active edges take the raw pair $(b,a)$ or $(a,b)$ to give the prescribed sign. On inactive edges take $(b,b)$. Let $l_i$ be $w/d$ times the active degree of vertex $i$. Use the singleton variance
$$
b+2(l_i-t_q/w+\lambda_q X_{ii}-2\delta).
$$
The edge contribution to diagonal $i$ is $b/2-l_i$. Adding half the singleton variance gives exactly $\lambda_q(1+X_{ii})$. With probability tending to one over **all** blocks,
$$
\max_i |l_i-t_q/w|\le\delta/2,\qquad
\max_i|\lambda_q X_{ii}|\le\delta/2 .
$$
For the degrees use Hoeffding with exponent of order at least $d/q$. For the diagonal the sign-sum variance proxy is $t_q D_{ii}=O(q^{-5})$, giving exponent at least of order $q^4$. A union bound over $mN=O(q^{10})$ suffices. The resulting singleton range $[b-6\delta,b-2\delta]$ lies in $[a,b]$ eventually.

Also $dH_{\rm off}$ equals $w^2$ times the fraction of all active edges. For $t<w^2$ its expectation eventually exceeds $t$ by $w^2/q$, and there are $mNd/2\asymp q^{13}$ independent edge decisions. For $t=w^2$ every edge is active. Thus $H\ge t/d$ with probability tending to one, including at the boundary. Condition the **full prior** on feasibility and separation. This changes every test's power by $o(1)$, by total variation contraction through sampling. We compute the likelihood limit before conditioning. Conditioning on the global edge count need not preserve block independence.

### The likelihood limit

After dividing the observation by $\sqrt{\lambda_q}$, the one-block mixture likelihood satisfies under the null
$$
\ell=1+\tau_q h_C+\rho,\qquad
\mathbb E_0\rho=0,\quad\mathbb E_0\rho^2=O(q^{-10}),\quad
\mathbb E_0 h_C^2=v_q .
$$
This is (2)–(3) of [the audit](polar-audit.md). Gaussian polynomial hypercontractivity gives $\mathbb E_0 h_C^4\le 3^8 v_q^2$. For the $m$ independent blocks, the sum of remainders tends to zero in second norm and the sum of their squares tends to zero in probability. Also $\max_j |h_{C,j}|\to0$ in probability and $\sum_j h_{C,j}^2-mv_q\to0$ in second norm since $m v_q^2\to0$. Consequently the log expansion is valid with high probability. Its cubic error is bounded there by a constant times $\max_j|\ell_j-1|\sum_j(\ell_j-1)^2=o_P(1)$. Lyapunov's CLT gives
$$
\sum_{j=1}^m\log\ell_j
=\tau_q\sum_{j=1}^m h_{C,j}-m\tau_q^2v_q/2+o_P(1)
\ \Longrightarrow\ N(-I/2,I),\qquad
I=2c\left(\frac{t}{(b-t/w)^2}\right)^2 .
$$
The product likelihood has bounded second moment by (2) of the audit and (4). Exponential tilting therefore gives the $N(I/2,I)$ limit of the log likelihood under the unconditioned mixture. The likelihood-ratio test's limiting power at size $\alpha$ is $\Phi(\Phi^{-1}(\alpha)+\sqrt I)$ by continuity of the limiting quantiles. Every composite-null level-$\alpha$ test is level $\alpha$ at $\lambda_q I$, so Neyman–Pearson and the feasibility conditioning bound its worst power above by the first line of (1) asymptotically.

## 4. A single test that attains the bound

Use the block diagonal weight $B$ with identical blocks $C+q^{-6}I_N$. The small diagonal addition makes pure diagonal alternatives detectable without paying a first-order variance cost. Let
$$
\widehat\lambda=\|x\|^2/r,\qquad \widehat T=h_B(x/\sqrt{\widehat\lambda}).
$$
Reject for large $\widehat T$ using its scalar-null upper quantile, randomizing at ties as needed. Its null law is independent of scale. This particular weight uses no knowledge of the target $t$ or the noise bounds.

For analysis put $z=x/\sqrt\lambda$, $E=\Sigma/\lambda-I$, $u=\operatorname{diag}E$, and $T=h_B(z)$. By (2),
$$
\mu=\mathbb E T=\frac18 u^\top K_Bu+\frac{e}{4\lambda^2}rH_{\rm off},
\quad K_B\succeq 3q^{-6}I,\quad \|K_B\|_{\rm op}=O(q^{-3}).
\tag{6}
$$
If $\mu$ is bounded, $\|u\|^2=O(q^6)$, so $d(H-H_{\rm off})=O(q^{-1})$. Thus along any such alternative sequence $dH_{\rm off}\ge t-o(1)$ and $\lambda\le b-t/w+o(1)$ by (5). Since $dH_{\rm off}\le w^2$, bounded means are impossible for $t>w^2$. Otherwise
$$
\liminf\mu\ge \frac{2c\,t}{(b-t/w)^2},
$$
using $er/(4d)=m v_q\to2c$.

### Controlling the fluctuations uniformly

Let $Z$ be standard normal in $\mathbb R^r$ and realize $z=LZ$, $L=(I+E)^{1/2}$. The following coupling holds uniformly over the raw variance box:
$$
\|h_B(LZ)-\mu-h_B(Z)\|_2^2
\le C_{a,b}\big(\|E\|_F^2\|B\|_F^2/r+q^{-3}\mu\big).
\tag{7}
$$
Here and below constants can also depend on a compact range of positive $m/q^6$.

To check (7), write $R$ for the symmetric four-tensor whose polynomial is $\sum_{ij}B_{ij}y_i^2 y_j^2$. Its $iiii$ entry is $B_{ii}$ and each permutation of $iijj$ for distinct indices has value $B_{ij}/3$. Then $8h_B$ is its fourth Hermite polynomial. The one-versus-three flattening has pairwise orthogonal rows because all index multiplicities must be even. Their norms are equal by translations and block permutations. Thus the flattening operator norm is $\|R\|_F/\sqrt r\le\|B\|_F/\sqrt r$.

Expanding the Gaussian generating function at $LZ$ multiplies the generating function at $Z$ with argument $L^\top y$ by $\exp(y^\top E y/2)$. The fourth chaos changes by the tensor $((L^\top)^{\otimes4}-I)R$. By telescoping one slot at a time its norm is at most $C_{a,b}\|L-I\|_F\|B\|_F/\sqrt r$. Use $\|L-I\|_F\le\|E\|_F$ and bounded $\|L\|_{\rm op}$. The second chaos of $8h_B(LZ)$ has coefficient matrix $6 L^\top (R:E)L$ with
$$
R:E=\tfrac13\left(\operatorname{diag}(Bu)+2 B\circ E\right).
$$
Its diagonal is $K_B u/3$ and its off-diagonal is $2e E_{ij}/3$ on allowed edges, zero elsewhere. Consequently its squared norm is bounded by a constant times $\|K_B\|_{\rm op} u^\top K_B u+e^2\sum_{i\ne j} E_{ij}^2=O(q^{-3}\mu)$. The constant chaos is removed by subtracting $\mu$. Orthogonality and the factorial norms of Gaussian chaoses prove (7).

Under the null $h_B(Z)$ converges to $N(0,2c)$ by the preceding block CLT. The added weight has squared norm $r q^{-12}=O(q^{-2})$, and $\|B\|_F^2=O(1)$. If $\mu$ stays bounded, then $\|E\|_F^2/r=O(q^{-3})$ by the diagonal control and the edge cap, so (7) gives the same centered limit. If $\mu\to\infty$, bounded covariance ratios give $\|E\|_F^2/r=O(1)$ and (7) yields $T/\mu\to1$ in probability.

### Estimating the scale

The weight $B$ has constant row sum $l$ and constant diagonal $b_0$. With $\Delta=\|z\|^2/r-1$, direct expansion gives
$$
\widehat T=(1+\Delta)^{-2}
\left(T-\frac{l+2b_0}{8} r\Delta^2\right).
$$
Here $\Delta=O_P(r^{-1/2})$ uniformly by the Gaussian norm variance and $\operatorname{tr} E=0$. Also $l+2b_0=O(q^{-3})$. Thus the centered normal limit for bounded $\mu$ and the relative concentration for diverging $\mu$ transfer to $\widehat T$. Under the null the upper quantile tends to $\sqrt{2c}\,\Phi^{-1}(1-\alpha)$. For any sequence of alternatives, pass to a subsequence on which $\mu$ tends to a finite value or infinity. The mean bound and these two limits give the lower bound on worst power in (1). This subsequence argument applies to approximate worst cases as well.

For two replicates with arbitrary common mean take their normalized difference for this test. For the converse use the conditional mean prior in the [audit](polar-audit.md) after the feasibility conditioning. The independent normalized sum carries no information in that comparison.

## 5. Computation and limitations

[The implementation](polar_power.py) uses the spectral projector polynomial and a Fourier transform on $\mathbb F_q^4$. It expects one row of **basis coordinates per block**, in lexicographic vertex order with the first positive nonsquare as the graph parameter. It never forms the full projection. The score uses one global empirical scale. The simulation rank with finitely many references controls size, while the theorem uses the exact null quantile. Fixed Monte Carlo resolution can change limiting power.

```python
import numpy as np
from polar_power import score, pvalue, limiting_power

rng = np.random.default_rng(42)
x = rng.standard_normal((6, 3**4))
print(score(x, 3), pvalue(x, 3, rng, draws=99))
print(limiting_power(alpha=.05, a=1., b=3., c=100., t=.25))
```

At $q=3$ we also form the entire rectangular frame and directly compress raw profiles with partial and full activation. This verifies the covariance, scale, off-diagonal mass and variance ceiling on two seeded examples. It does not estimate a feasibility probability.

[Checks](check_polar.py) compare the Fourier score with a dense eigenprojection and the general quartic formula at $q=3,5$, verify the scale-free rank, and integrate 24 indefinite quartic scores by Gaussian quadrature, including the second-chaos matrix in (7). Exact arithmetic verifies the coefficient identities at 100 odd integer parameters. Only odd primes are used to construct the graphs. The checks do not certify uniform asymptotics.

[Butucea and Zgheib](https://arxiv.org/abs/1409.1429) study sharp covariance tests with repeated observations and ellipsoidal constraints, including [Toeplitz models](https://arxiv.org/abs/1506.01557). [Arias-Castro, Bubeck and Lugosi](https://arxiv.org/abs/1202.5536) study detection of positive correlations. The model here allows both signs and unknown diagonal perturbations generated through one fixed compression of independent variances. Gaussian shift limits and sharp testing via mixture likelihoods have extensive precedent. The proposed conclusion is specific to the stated graph sequence. Its originality is unresolved.
