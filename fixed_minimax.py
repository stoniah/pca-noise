"""Numerical illustration of the optimal translation constant in fixed-affine.md.

Uses the GOE Airy determinant of Ferrari and Spohn and Nyström quadrature.
Finite-interval searches and quadrature comparisons are not certified bounds.
"""
import numpy as np
from scipy.optimize import minimize_scalar, root
from scipy.special import airy, roots_legendre


def distribution(order, cutoff):
    nodes, weights = roots_legendre(order)
    nodes = (nodes+1)*(cutoff/2)
    weights = np.sqrt(weights*(cutoff/2))
    loc = np.add.outer(nodes, nodes)
    factor = np.outer(weights, weights)
    identity = np.eye(order)

    def evaluate(s):
        arg = loc+s
        ai, aip, _, _ = airy(arg)
        kernel = ai*factor
        first = aip*factor
        second = arg*kernel
        c = identity-kernel
        value = np.linalg.det(c)
        u = np.linalg.solve(c, first)
        slope = -np.trace(u)
        curvature = -np.trace(np.linalg.solve(c, second)+u@u)
        return value, value*slope, value*(slope*slope+curvature)

    return evaluate


def solve(order, cutoff):
    measure = distribution(order, cutoff)
    # Start with a grid search on the dual (two-point) objective.
    grid = np.linspace(-6, 5, 111)
    f = np.array([measure(t)[1] for t in grid])
    assert np.all(f > 0)
    scores = (grid[None, :]-grid[:, None])/np.add.outer(1/f, 1/f)
    i, j = np.unravel_index(scores.argmax(), scores.shape)

    def equations(pair):
        x, y = pair
        _, left, dl = measure(x)
        _, right, dr = measure(y)
        z = (x*left+y*right)/(left+right)
        return [(z-x)*dl-left, (y-z)*dr+right]

    sol = root(equations, (grid[i], grid[j]), tol=1e-11)
    assert np.linalg.norm(equations(sol.x)) < 1e-9
    x, y = sol.x
    left, right = measure(x)[1], measure(y)[1]
    z = (x*left+y*right)/(left+right)
    k = (z-x)*left
    assert x < z < y
    # Compare with maximizing the primal loss on either side at that z.
    for bounds in [(-6, z), (z, 5)]:
        check = minimize_scalar(lambda t: -abs(t-z)*measure(t)[1],
                                bounds=bounds, method="bounded")
        assert check.success and abs(check.fun+k) < 1e-8
    assert np.max(f*abs(grid-z)) < k+1e-9
    return np.array([x, y, z, k, measure(0)[0]])


if __name__ == "__main__":
    print("order cutoff  left  right  center  loss coefficient  F1(0)")
    results = []
    for order, cutoff in [(28, 16), (40, 20), (56, 24)]:
        answer = solve(order, cutoff)
        print(order, cutoff, *(f"{v:.10f}" for v in answer), flush=True)
        results.append(answer)
    np.testing.assert_allclose(results[-2], results[-1], atol=1e-8, rtol=0)
