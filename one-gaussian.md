# One Gaussian residual vector can detect anisotropy it cannot measure

**Research draft · 30 December 2026**

[Replicate theorem](replicates.md) · [General errors](small-samples.md) · [Code and quadrature](one_gaussian.py)

The [half-leverage calculation](half-leverage.md) proposes a sharper test for dense designs at the boundary, including two stacked orthogonal bases. The [leverage-weighted test](leverage-test.md) improves the testing guarantee here to order $r^{-1/2}+\min(n-r,r)^{3/4}/r$ for arbitrary designs. It reaches the sharp worst-design floor through $n-r=O(r^{2/3})$. The estimation results below are unchanged.

What happens with two Gaussian replicates sharing an arbitrary unknown mean? Differencing gives a single centered Gaussian vector. After a general projection this can be enough to test sphericity consistently even when the magnitude of the departure cannot be estimated consistently.

## 1. The risk

Use the [replicate notation](replicates.md) with $P=UU^\top$ of rank $r$ in $n$ rows. The raw Gaussian noises are independent with a common variance profile $v_i\in[a,b]$, $0<a<b$. Consider either **one** observation with known zero mean or **two** independent observations with arbitrary common mean in the range of $P$. The residual covariance in basis coordinates is $\Sigma=U^\top\operatorname{diag}(v)U$. Write $\lambda=\operatorname{tr}(\Sigma)/r$, $\theta=\operatorname{tr}(\Sigma^2)/r$ and $H=\theta-\lambda^2$.

**Theorem.** For either $\theta$ or $H$, in either experiment, the worst-design minimax mean squared error for $n\ge r\ge 8$ has order

$$
\boxed{\displaystyle \frac1r+\min\left\{1,\left(\frac{n-r}{r}\right)^2\right\}.}
$$

The estimator knows the projection. Thus uniform consistency for these functionals holds exactly when $n-r=o(r)$ as $r\to\infty$. This threshold concerns estimation over all designs. Even when $n-r$ is proportional to $r$, testing $H=0$ against $H\ge C r^{-1/4}$ is possible for any fixed positive error budgets with a suitable constant. A [later result](sparse-frames.md) gives sharp testing rates for sparse projection bases with any fixed bound on nonzeros per row. The unrestricted testing rate remains open.

### Upper bound

Let $y$ denote the observation, or the difference of the two observations divided by $\sqrt2$. Put $A=P\circ P$, $h_i=P_{ii}$, $D=\operatorname{diag}(h)$, $B=D^{-1/2}AD^{-1/2}$ and $w=D^{1/2}v$, deleting zero rows. Use

$$
T=\frac{1}{3r}\sum_i\frac{y_i^4}{h_i},\qquad
\widehat\lambda=\operatorname{clip}_{[a,b]}(\|y\|^2/r).
$$

The variances of the entries are $(Av)_i$. Gaussian fourth moments give $\mathbb E T=w^\top B^2 w/r$. As $0\preceq B\preceq I$ and $B\sqrt h=\sqrt h$,

$$
0\le \theta-\mathbb E T\le w^\top(I-B)w/r
=\frac{1}{2r}\sum_{ij}P_{ij}^2(v_i-v_j)^2
\le \frac{(b-a)^2}{2r}\min\{r,n-r\}.
$$

Indeed the off-diagonal mass is $\sum_i h_i(1-h_i)\le\min\{\sum_i h_i,\sum_i(1-h_i)\}$. This yields a design-specific bias bound as well.

Let $C=U\Sigma U^\top$. Gaussian pairings give

$$
\operatorname{Cov}(y_i^4,y_j^4)=72 C_{ii}C_{jj} C_{ij}^2+24 C_{ij}^4 .
$$

Since $C_{ii}\le b h_i$ and $\|C\|_F^2\le b^2r$, this implies $\operatorname{Var}T\le96b^4/(9r)$. Also $\mathbb E(\widehat\lambda-\lambda)^2\le2b^2/r$. Use $T$ for $\theta$ and $T-\widehat\lambda^2$ for $H$, optionally clipping to the parameter ranges. This proves both risk upper bounds.

### A testing consequence

The untruncated difference $T-\widehat\lambda^2$ estimates $J=\mathbb E T-\lambda^2$ with mean squared error at most $38 b^4/r$ by the squared triangle inequality. If $w_0=w-\lambda\sqrt h$, then

$$
J=\|B w_0\|^2/r,\qquad
H=w_0^\top B w_0/r,\qquad
H^2/b^2\le J\le H .
$$

The inequalities follow by Cauchy–Schwarz and contraction. Thus $J$ and $H$ vanish together. Rejecting when the difference exceeds $b^2\sqrt{38/(\alpha r)}$ controls size by Markov and gives the stated power for large enough $C$. The bias bound also gives a sufficient separation of order $r^{-1/2}+(n-r)/r$, useful at low fitted rank. This is a conservative test on the squared distance scale.

## 2. Two covariance mixtures with the same observations

Take $v_0=(a+b)/2$ and fixed $0<\delta<(b-a)/4$. Work first with a single block of three rows and two residual dimensions. For $i=0,1,2$ let $\omega_i=2\pi i/3$ and take basis rows

$$
u_i=\sqrt{2/3}\,(\cos\omega_i,\sin\omega_i),\qquad
F(\phi)=\begin{pmatrix}\cos\phi&\sin\phi\\\sin\phi&-\cos\phi\end{pmatrix}.
$$

The row outer products are $(I+F(2\omega_i))/3$ and sum to $I$. Let $\phi$ be uniform on $[0,2\pi)$. Compare the following priors on admissible raw variances.

| Prior | Raw variances | Residual covariance |
| --- | --- | --- |
| Rotated | $v_0+2\delta\cos(2\omega_i-\phi)$ | $v_0 I+\delta F(\phi)$ |
| Scalar | $v_0+\delta\cos\phi$ in all three rows | $(v_0+\delta\cos\phi)I$ |

For the first identity use the sum of the three outer products of the unit vectors at angles $2\omega_i$, which is $3I/2$. For any fixed test vector of angle $\gamma$, its quadratic form divided by its squared norm under the first prior is $v_0+\delta\cos(\phi-2\gamma)$. This has the same law as $v_0+\delta\cos\phi$. Thus the two centered Gaussian mixtures have identical characteristic functions. Equivalently, a uniformly rotated ellipse gives a uniform output angle, while the length is a standard Gaussian radius multiplied by the square root of the variance along a random direction.

Yet the expected trace of squared covariance differs by $\delta^2$ on the block. The rotated value is $2v_0^2+2\delta^2$, and the scalar expectation is $2v_0^2+\delta^2$. Both have expected trace $2v_0$.

Use $m=\min\{n-r,\lfloor r/2\rfloor\}$ independent blocks under each prior, followed by $r-2m$ identity dimensions at variance $v_0$ and zero rows as needed. This takes $r+m\le n$ rows. The full data laws still agree. The two expected $\theta$ values differ by $m\delta^2/r$. The expected $H$ gap is at least as large, since $\lambda=v_0$ under rotation and the scalar prior adds variance to $\lambda$ at unchanged expectation. Here the scalar draws are independent **between blocks**. That prior need not make the entire covariance spherical, so this is not a testing lower bound.

For two replicates, given the covariance, draw a common mean in basis coordinates with distribution $N(0,(bI-\Sigma)/2)$. This is a prior on allowed deterministic parameters. The normalized sum of the two observations now has covariance $bI$ and is independent of the normalized difference conditional on the covariance, after integrating the mean. Its conditional distribution is fixed across all covariances. This proves exact equality of the two full data distributions also in the second experiment.

By Jensen, an estimator with the same marginal law under the two priors incurs worst squared risk at least one quarter of the squared gap in prior expectations. This gives the second term. For the $1/r$ floor take an identity projection with padding. Give $\lfloor r/2\rfloor$ active dimensions one fixed interior variance and the remainder a distinct fixed interior variance. Change the first variance by a small constant times $1/\sqrt r$. Both $\theta$ and $H$ change by order $1/\sqrt r$ by direct differentiation. With zero means the relative entropy for one or two observations is bounded by a constant times the squared perturbation coefficient. Pinsker and midpoint testing give the floor. $\square$

## 3. Checks and scope

[one_gaussian.py](one_gaussian.py) constructs the triangular frame and compares characteristic functions at 100 directions by angular quadrature. A separate Gaussian quadrature checks the estimator mean and variance at 24 orientations, including the leverage scaling. Run `python3 -B one_gaussian.py` with NumPy. These numerical checks complement the hand proof.

[Li and Yao](https://doi.org/10.1016/j.ecosta.2018.01.001) study residual tests for heteroskedasticity in high-dimensional regressions. [Dobriban et al.](https://arxiv.org/abs/1807.00347) analyze squared projection matrices for robust inference. Here the design is fixed, the estimands refer to the residual covariance, and both lower-bound priors use the same known projection. The mixture identity is a basic rotational calculation. Priority for the minimax comparison is unresolved.
