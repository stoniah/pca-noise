# A signed triangle correction to the magnitude experiment

**Hand proof · 30 December 2026**

[Likelihood audit and factor theorem](folded-factors.md) · [One factor](folded.md) · [Computation](folded_score.py) · [Independent checks](check_folded.py)

Two Gaussian models can have identical pairwise magnitude distributions but different total variation distances from independence. Under a fixed factor bound the first two asymptotic terms depend only on absolute correlations. At the next order the **sign of a product around three coordinates** enters.

The [independent audit](folded-audit.md) recovers the uniform bound via a [product risk estimate](product-risk.md) and computes a candidate nonzero limit of the $n$-scaled remainder on a single pair.

## 1. Statement

Use the [simple alternatives and notation](folded-factors.md) for $n$ iid Gaussian rows with specified unit marginals and correlation matrix $R=(\rho_{ij})$. Compare magnitudes against independent matched marginals. Let $D^2=\sum_{i<j}\rho_{ij}^4$, $h=\sqrt n D$. Write
$$
\begin{aligned}
A&=\sum_{i<j<l}\rho_{ij}^2\rho_{jl}^2\rho_{li}^2,\qquad
B=\sum_{i<j}\rho_{ij}^6,\\
C&=\sum_i\sum_{\substack{j<l\\j,l\ne i}}\rho_{ij}^3\rho_{il}^3\rho_{jl},\\
v&=D^2+5A-4B-24C,\qquad G(x)=2\Phi(x/2)-1 .
\end{aligned}
$$
In $C$ each triangle occurs once with each choice of center. Its sign is unchanged by reversing the signs of individual coordinates. We use $C$ only for this signed sum and $\lesssim$ for inequalities up to a constant.

**Theorem.** Fix the number of factors, or the constant in [condition (3)](folded-factors.md). There are constants $d_0,c>0$ depending only on that bound such that for $0<D\le d_0$, uniformly in the dimension, loadings and row count,
$$
\left|\|P-Q\|_{\rm TV}-G(\sqrt{n v})\right|
\ \lesssim\ \frac{h}{n}\exp(-c h^2).
\tag{1}
$$
Here $v>0$ in this range. At $D=0$ the laws coincide. This is an asymptotic estimate with unspecified constants. It gives no numerical certificate at a particular dimension.

For $h$ in compact subsets of $(0,\infty)$ the equivalent expansion is
$$
\|P-Q\|_{\rm TV}=G(h)+\frac{n\varphi(h/2)}{2h}(5A-4B-24C)+O(n^{-1}),
\tag{2}
$$
with $\varphi$ the standard normal density. The $A,B$ terms have order at most $n^{-1/2}$ and $C$ at most $n^{-3/4}$. The comparison is to the independent null in both cases. Subtracting two such distances is not the distance between the alternatives.

### Examples

* For a single pair, $D=\rho^2$ and $B=D^3$. The first correction is $-2h^2\varphi(h/2)/\sqrt n$. For $m$ equicorrelated columns with positive off-diagonal correlation $\rho$, the coefficient of $\rho^6$ in $v$ is $5\binom m3-4\binom m2$. It changes sign between four and five columns.
* Take three columns with all off-diagonal correlations equal to $+\rho$ or all equal to $-\rho$, with $\rho=(3n)^{-1/4}$. Both are admissible for large $n$, for example with three factors by a matrix square root. In both cases $h=1$, and every pair has the same folded law in the two models. But $C=\pm3\rho^7$. Subtracting the positive case from the negative case in (2) gives
  $$
  72\varphi(1/2)n(3n)^{-7/4}+O(n^{-1}).
  $$
  Thus a uniform $O(n^{-1})$ error based only on pairwise magnitude laws is impossible.

## 2. A one-row transform and the missing mixed moment

Write $L$ for the original one-row likelihood with fresh independent signs attached. Expectations in the proof are under the independent null. Define
$$
z=1/2+it,\qquad b_t=1/4+t^2,\qquad \psi(t)=\mathbb E L^z .
$$
For $x=0$ use $x^z=0$. The exact overlap formula is
$$
1-\|P-Q\|_{\rm TV}
=\frac{1}{2\pi}\int_{\mathbb R}\frac{\operatorname{Re}(\psi(t)^n)}{b_t}\,dt ,
\tag{3}
$$
where the numerator denotes the real part **after** taking the power. Indeed $\min(1,x)=\sqrt x\,e^{-|\log x|/2}$, and the Fourier transform of $e^{-|u|/2}$ is $1/b_t$. Fubini uses $\mathbb E\sqrt L\le1$. For a Gaussian log likelihood $N(-nv/2,nv)$ under the null the numerator becomes $\exp(-n b_t v/2)$ and the overlap is $1-G(\sqrt{nv})$.

Use the [modified likelihood expansion (4)](folded-factors.md), with $\delta=\widetilde L-1=S+T+U+E$. Its mean is zero, and
$$
\|S\|_2=D,\qquad \|T\|_2^2=8A,\qquad
\|U\|_4\lesssim D^2,\qquad \|E\|_4\lesssim e^{-c/\sqrt D}.
$$
The cycle bound gives $6A\le(\sqrt2D)^3$ and $B\le D^3$. Hypercontractivity yields $\|S\|_4\lesssim D$ and $\|T\|_4\lesssim D^{3/2}$. Orthogonality to $U$ is essential for the second line below:
$$
\begin{aligned}
\mathbb E|\delta|^4&=O(D^4),\\
\mathbb E\delta^2&=D^2+8A+O(D^4),\\
\mathbb E\delta^3&=8B+6A+48C+O(D^4).
\end{aligned}
\tag{4}
$$
To verify the third line put $Y_i=H_2(X_i)$. The $Y_i$ are independent, centered, have second moment one and third moment $2\sqrt2$. In $S^3$ only a tripled edge or three edges of a triangle survive, giving $8B+6A$. In $S^2T$ the two edges must join the three vertices of the triangle. For each center there are two orders, a $2\sqrt2$ from $T$, and a $2\sqrt2$ from the third moment at that center. Thus $\mathbb E S^2T=16C$, and $|C|\lesssim D^{7/2}$ by Hölder. The remaining terms are $O(D^4)$. Omitting this mixed moment would give an incorrect error order. In particular orthogonality of $S$ and $T$ says nothing about orthogonality of $S^2$ and $T$.

Taylor expansion of $(1+\delta)^z$ to degree three has expected remainder $O(b_t^2D^4)$. For $|\delta|\le1/2$ use the fourth derivative. Elsewhere bound the function by $\sqrt{1+\delta}$ and each subtracted term by a constant times $(1+|t|)^4|\delta|^4$. This avoids any negative-moment hypothesis. To pass to the true law, $r\mapsto r^{1+2it}$ on $[0,\infty)$ is Lipschitz with constant $|1+2it|$. Consequently
$$
|\psi(t)-\mathbb E\widetilde L^z|
\le |1+2it|\left(\mathbb E|L-\widetilde L|\right)^{1/2}
\lesssim (1+|t|)e^{-c/\sqrt D}.
$$
This avoids a product total variation error proportional to $n$ when $h$ is large.

Since $z(z-1)=-b_t$ and $z-2=-3/2+it$, for $|t|\le\epsilon/D$ we obtain
$$
\log\psi(t)=-b_t v/2-i b_t t\,m_3/6+O(b_t^2D^4),
\qquad m_3=8B+6A+48C .
\tag{5}
$$
Indeed $|\psi-1|\lesssim b_t D^2$ there, so the log about one costs another $O(b_t^2D^4)$. The exponent uses $v=D^2+8A-m_3/2$. In particular $v=D^2+O(D^3)$ and $\psi(0)\le e^{-cD^2}$. Choose $\epsilon$ and then $d_0$ sufficiently small so the real error in (5) consumes at most half the leading decay.

## 3. Integrating the central range

On $|t|\le\epsilon/D$, comparison of exponentials and $1-\cos x\le x^2/2$ give
$$
\left|\operatorname{Re}(\psi(t)^n)-e^{-n b_t v/2}\right|
\lesssim e^{-c h^2 b_t}
\left(n b_t^2D^4+n^2 b_t^2t^2D^6\right).
$$
The imaginary cubic contribution costs its **square** after taking real parts. Divide by $b_t$ and extend this nonnegative bound to the whole line. The integral is at most a constant times
$$
e^{-c' h^2}\left[nD^4(h^{-1}+h^{-3})
+n^2D^6(h^{-3}+h^{-5})\right]
\lesssim e^{-c''h^2}\,h/n
$$
by $h=\sqrt nD$, reducing the exponential constant in the last step. Merely bounding imaginary errors in absolute value before symmetrizing could lose an order.

## 4. A uniform gap away from zero frequency

We give details because a pointwise CLT for the row sums alone does not bound the remainder in (1).

**Polynomial lemma.** Let $V$ be a polynomial of degree at most six in any finite number of independent standard normals, centered with variance in $[1,2]$. For every fixed $\epsilon>0$,
$$
\sup_{|\xi|\ge\epsilon}\left|\mathbb E e^{i\xi V}\right|\le1-\eta_\epsilon
$$
for some $\eta_\epsilon>0$ independent of the dimension and coefficients.

Take independent standard Gaussian vectors $X,Y$ and use the random trigonometric polynomial $f(\theta)=V(X\cos\theta+Y\sin\theta)$, of degree at most six. For every $\theta$ its law is that of $V$. With probability at least an absolute constant, $|f(0)-f(\pi/2)|\ge1$ by the second and fourth moments of the independent difference and hypercontractivity. Also $\mathbb E\|f'\|_\infty^2$ is bounded, since the finite Fourier sum and Cauchy–Schwarz bound $\|f'\|_\infty^2$ by a degree-dependent constant times the circle average of $f^2$. Thus with uniformly positive probability both the oscillation is at least one and the Lipschitz constant is bounded by a fixed $M$.

On those draws the conditional value at a uniform angle dominates Lebesgue measure on some interval of length one times $1/(2\pi M)$. Indeed the image of the preimage of any measurable subset of that interval covers the subset, and a Lipschitz map can increase length by at most $M$. The unit interval characteristic function has modulus $|\sin(\xi/2)/(\xi/2)|$, uniformly below one outside $(-\epsilon,\epsilon)$. Take absolute values conditionally and then average. This proves the lemma.

Apply the lemma to $V=(S+T)/D$ using (4) and orthogonality. For the modified likelihood,
$$
|\mathbb E\widetilde L^z-\mathbb E e^{it(S+T)}|\lesssim D+|t|D^2.
\tag{6}
$$
First discard $\sqrt{\widetilde L}$ at expected cost at most $\mathbb E|\delta|$. Give the phase any value of modulus one at zero likelihood. On $|\delta|\le1/2$ the phase error is at most $|t|(|U+E|+C_0\delta^2)$ for a numerical constant $C_0$. The complement has probability $O(D^4)$. Using the transfer bound after (4), for some small fixed $a>0$ we have
$$
|\psi(t)|\le 1-\eta_\epsilon/2
\qquad (\epsilon/D\le |t|\le a/D^2)
$$
by reducing $d_0$ once more. This interval extends to order $D^{-2}$ because we kept $T$ in the polynomial. Its contribution to (3) is $O(D e^{-cn})$. The same bound holds for the entire Gaussian comparison integral outside the central range. This is at most a constant times $(h/n)e^{-c'h^2}$.

Beyond $a/D^2$ use $|\psi(t)|\le\psi(0)$ and integrate $1/b_t$. The cost is $O(D^2 e^{-c h^2})$, also absorbed into (1). This completes the proof, including $h$ approaching zero. Expanding the Gaussian term at fixed positive $h$ gives (2).

## 5. Independent calculations

[Exact checks](check_folded.py) use Gaussian precision determinants rather than Hermite coefficients. With correlation $I+tA_0$, take $m$ independent diagonal sign conjugates $A_i$ of $A_0$. Conditional on signs, the integral of the product of the $m$ likelihoods equals
$$
\det(I-tB_0)^{-1/2},\qquad
(B_0)_{ij}=\begin{cases} A_i & i\ne j,\\0&i=j ,\end{cases}
$$
where the entries displayed are blocks. To see it, start from block diagonal $I+tA_i$ and subtract the block column of $tA_i$ times the block row of identities. The determinant lemma gives the product of the covariance determinants times the determinant of $\sum_i(I+tA_i)^{-1}-(m-1)I$, precisely the Gaussian integral factors near zero. Averaging the trace series through order seven gives the coefficients in (4), including the signed term, on 13 small moment problems. These are local coefficient checks. At the sample parameters of a diffuse high-dimensional signal those unmodified moments can be infinite.

### Two columns

The earlier [simulation](check_orbits.py) used 8,000 replicates at $n=4096$. We independently integrated (3) for the folded bivariate likelihood, with $q=\rho^2=h/\sqrt n$,
$$
L(x,y)=(1-q)^{-1/2}
\exp\left(-\frac{q(x^2+y^2)}{2(1-q)}\right)
\cosh\left(\frac{\sqrt q\,xy}{1-q}\right).
$$

| $n$ | $h$ | Leading | Linear correction (2) included | Quadrature |
| ---: | ---: | ---: | ---: | ---: |
| 1,024 | 1 | 0.382925 | 0.360921 | 0.366138 |
| 4,096 | 0.5 | 0.197413 | 0.194392 | 0.194463 |
| 4,096 | 1 | 0.382925 | 0.371923 | 0.373463 |
| 4,096 | 1.5 | 0.546745 | 0.525572 | 0.529987 |
| 16,384 | 1 | 0.382925 | 0.377424 | 0.377850 |

At $n=4096$ the previous estimates were 0.1958, 0.3698 and 0.5294. All three are within two of their reported Monte Carlo standard errors of the quadrature values. Finite-row effects explain the earlier discrepancies with the leading curve. The correction need not be numerically accurate at small samples.

For $0<q\le1/16$, the quadrature truncation at $|t|=2/q$ has a simple separate bound. On $|x|\le1/2$, $0\le y^2\le4$ the derivative of $\log L$ in $y^2$ is negative with magnitude between $q/3$ and $8q/15$, using $\tanh z\le z$ for $z\ge0$. Also $\sqrt L\ge0.93$ there. Given such $x$, the measure of $\log L$ weighted by $\sqrt L$ contains a uniform component on an interval of length $4q/3$ with mass at least $0.93\,f_{\chi^2_1}(4)(4q/3)/(8q/15)$, since the chi-square density decreases. The probability of this $x$ range exceeds $0.35$. Together the mass exceeds $0.02$. For $|t|\ge2/q$ the uniform component has Fourier modulus relative to its mass at most $0.75$ by the sinc bound for arguments at least $4/3$. Thus $|\psi(t)|\le0.995$ and the discarded overlap is at most $q(0.995)^n/(2\pi)$. On the retained interval, increasing Gaussian quadrature from 64 to 112 nodes per coordinate and doubling frequency subdivisions changed all entries by less than $2\cdot10^{-12}$. This stability check does not certify the interior integration error.

### Three columns

For the two signed triangles of Section 1 we evaluated the original density directly by averaging four distinct coordinate sign conjugations and used (3). The predicted difference includes only the displayed $n^{-3/4}$ term.

| $n$ | TV at negative correlation | TV at positive correlation | Difference | Predicted difference |
| ---: | ---: | ---: | ---: | ---: |
| 4,096 | 0.382355 | 0.376224 | 0.006131 | 0.007240 |
| 65,536 | 0.382426 | 0.381559 | 0.000867 | 0.000905 |
| 1,048,576 | 0.382749 | 0.382637 | 0.000112 | 0.000113 |

Using 28 versus 44 Gaussian nodes per coordinate and increasing the frequency cutoff from 12 to 20 changed these values by less than $10^{-8}$. This is a numerical check only, with no rigorous tail bound for this three-column computation.

### Reproduce

```python
import numpy as np
from folded_score import score, terms, tv_approx

b = np.array([[.15, .16], [.3, -.05], [.18, .07]])
print(terms(b), tv_approx(4096, terms(b)))
print(score(np.array([1., .2, .4]), b))
```

Run `python3 -B check_folded.py` for exact arithmetic and `python3 -B -c "from check_folded import numerical; numerical()"` with NumPy and SciPy for the quadrature. [The implementation](folded_score.py) takes the actual loadings $b_i$, including signs. For several factors changing their relative directions matters. The optional streaming path evaluates each inner product squared with features $b_i^{\otimes2}$ and each cube with $b_i^{\otimes3}$. Its working storage for the coefficient sums is $O(k^6)$, avoiding a dense matrix on columns. Nearly orthogonal features can suffer cancellation there. Use the dense path to check small values.

## 6. Comparison

The fact that squared observations can see cycle signs is elementary. For a Gaussian row and a nonnegative diagonal matrix $Z$, $\mathbb E\exp(-X^\top Z X/2)=\det(I+R Z)^{-1/2}$ by Gaussian integration. Expanding the determinant gives principal minors, including the signed triple product already at order three. [Recovery of cycle signs from principal minors](https://arxiv.org/pdf/1703.00539#page=4) is also studied for determinantal point processes. The narrower question here is when cycle signs enter the **distance from independence**, after integrating over the likelihood boundary.

Gaussian limits for repeated likelihood experiments and higher-order corrections have a substantial literature. Relevant analogues include [Dong, Roth and Su, Theorems 3.4–3.5](https://arxiv.org/pdf/1905.02383#page=19), [Wang et al. on Edgeworth composition](https://arxiv.org/abs/2206.04236) with [public code](https://github.com/HuaWang-wharton/EdgeworthAccountant/tree/6cd5a3eb973cfde5e734cb125119ef9ab26e0e00), and [Zhu, Dong and Wang on characteristic functions](https://arxiv.org/abs/2106.08567). The comparison of interest here is the explicit signed term and uniform overlap error for folded Gaussian rows with no full likelihood second-moment requirement. The arguments above are by hand. Originality remains unresolved.
