"""First residual PCA component with a fixed number of columns. See multi.md."""
import operator

import numpy as np

from overlap import ResidualOverlap


def pvalue(fit, residuals, *, rng, draws=999, reference="signs"):
    """Plus-one rank versus adjusted signs or a Gaussian reference.

    fit must use the default regularization, fixed orthonormal basis and
    variance class of ResidualOverlap. Calibration is asymptotic. The
    floating-point comparison includes numerical near-ties conservatively.
    """
    if not isinstance(fit, ResidualOverlap):
        raise TypeError("expected a ResidualOverlap instance")
    y = np.asarray(residuals, dtype=float)
    if y.ndim != 2 or y.shape[1] < 2:
        raise ValueError("expected at least two residual columns")
    draws = operator.index(draws)
    if draws < 1 or reference not in ("signs", "gaussian"):
        raise ValueError("need positive draws and either signs or gaussian")
    m = y.shape[1]
    a, b = np.triu_indices(m, 1)
    theta = np.array([fit.estimate(y[:, i], y[:, j]) for i, j in zip(a, b)])
    scale = np.sqrt(fit.rank*theta)
    gram = y.T @ y
    # Subtract the same diagonal offset from every score.
    gram -= np.eye(m)*gram.diagonal().max()
    observed = np.linalg.eigvalsh(gram)[-1]
    if reference == "signs":
        t = fit.u.T @ y
        norms = np.linalg.norm(t[:, a]*t[:, b], axis=0)
        scale = np.divide(scale, norms, out=np.zeros_like(scale), where=norms > 0)
    count = 0
    for start in range(0, draws, 128):
        size = min(128, draws-start)
        copies = np.broadcast_to(gram, (size, m, m)).copy()
        if reference == "signs":
            signed = t*(2*rng.integers(2, size=(size, *t.shape), dtype=np.int8)-1)
            cross = (signed.transpose(0, 2, 1) @ signed)[:, a, b]
        else:
            cross = rng.standard_normal((size, len(a)))
        copies[:, a, b] = copies[:, b, a] = scale*cross
        scores = np.linalg.eigvalsh(copies)[:, -1]
        count += np.count_nonzero((scores >= observed) |
                                  np.isclose(scores, observed, rtol=1e-12, atol=1e-14))
    return (count+1)/(draws+1)
