"""Leading conditional edge shifts in edge-signs.md, using squared entries only."""
from math import sqrt

import numpy as np


def edge(n, p):
    """Marchenko-Pastur upper edge and Tracy-Widom scale, Gram divided by n."""
    if n < 2 or p < 2:
        raise ValueError("use at least two rows and two columns")
    root = sqrt(p/n)
    return (1+root)**2, (1+root)**(4/3)*root**(-1/3)*n**(-2/3)


def modifiers(x):
    """Return magnitude scores Z (normalized columns) and Y (white raw data).

    Last two axes are rows and columns. Y assumes raw standard normal entries.
    Z is invariant under column rescaling. No means are subtracted.
    """
    x = np.asarray(x, dtype=float)
    n, p = x.shape[-2:]
    if n < 2 or p < 2 or not np.isfinite(x).all():
        raise ValueError("use finite matrices of at least two rows and columns")
    squares = x*x
    energy = squares.sum(axis=-2, keepdims=True)
    if np.any(energy == 0):
        raise ValueError("zero column")
    a = squares/energy-1/n
    twice_pairs = (a.sum(axis=-1)**2).sum(axis=-1)-(a*a).sum(axis=(-2, -1))
    z = (n+2)*n*twice_pairs/(4*sqrt((n-1)*p*(p-1)/2))
    y = (squares.sum(axis=(-2, -1))-n*p)/sqrt(2*n*p)
    return z, y


def leading_shifts(x):
    """Leading conditional minus unconditional quantile in eigenvalue units.

    Returns the correlation shift, then the raw white covariance shift.
    These are asymptotic displacements, not standalone critical values.
    """
    x = np.asarray(x, dtype=float)
    n, p = x.shape[-2:]
    b, _ = edge(n, p)
    z, y = modifiers(x)
    return 2*sqrt(2)*b*z/(n*sqrt(p)), sqrt(2)*b*y/sqrt(n*p)


def correlation_terms(x):
    """First and second shifts on the standardized unit-column edge scale.

    Apply their sum via F(t - first - second). Both are asymptotic. See
    edge-triangle.md for the accuracy statement and small-sample warning.
    """
    x = np.asarray(x, dtype=float)
    if x.ndim < 2 or not np.isfinite(x).all():
        raise ValueError("use finite matrices")
    n, p = x.shape[-2:]
    if min(n, p) < 3:
        raise ValueError("triangle shifts need at least three rows and columns")
    scale = np.max(np.abs(x), axis=-2, keepdims=True)
    if np.any(scale == 0):
        raise ValueError("zero column")
    squares = (x/scale)**2
    a = squares/squares.sum(axis=-2, keepdims=True)-1/n
    sums = a.sum(-1)
    square_sums = (a*a).sum(-1)
    pair_sum = (sums**2-square_sums).sum(-1)/2
    tri = (sums**3-3*sums*square_sums+2*(a**3).sum(-1)).sum(-1)
    pairs = p*(p-1)//2
    triples = pairs*(p-2)//3
    var = (36*triples*(2/(n*(n+2)))**3
           * (n-1)*(n+2)*(n-2)*(n+4)/(8*n))
    b, h = edge(n, p)
    first = b*sqrt(p/n)*n*(n+2)*pair_sum/(h*(n-1)*pairs)
    second = 6*b*(p/n)*tri/(n*h*var)
    return first, second


def _fixed_cells(x):
    x = np.asarray(x, dtype=float)
    if x.ndim < 2:
        raise ValueError("use a matrix or a batch of matrices")
    n, p = x.shape[-2:]
    if n < 2 or p < 2:
        raise ValueError("use at least two rows and two columns")
    scale = np.max(np.abs(x), axis=(-2, -1), keepdims=True)
    if np.any(~np.isfinite(scale)) or np.any(scale == 0):
        raise ValueError("use finite matrices with positive Frobenius norm")
    cells = (x/scale)**2
    cells /= cells.sum(axis=(-2, -1), keepdims=True)
    return cells


def _fixed_quartic(cells):
    n, p = cells.shape[-2:]
    b, _ = edge(n, p)
    rows = cells.sum(-1)
    cols = cells.sum(-2)
    purity = ((rows**2).sum(-1) + (cols**2).sum(-1)
              - (cells**2).sum((-2, -1)))
    size = n*p
    mean = (n+p+1)/(size+2)
    variance = (4*(n-1)*(p-1)*(n+2)*(p+2)
                / ((size+2)**2*(size+4)*(size+6)))
    shift = 4*b*sqrt(p/n)*(purity-mean)/(p*(size+2)*variance)
    return rows, cols, purity, shift


def fixed_shift(x):
    """First shift for the top of p X.T X / ||X||_F^2 in eigenvalue units."""
    return _fixed_quartic(_fixed_cells(x))[-1]


def _fixed_cubic(cells, rows, cols):
    paths = cells*(rows[..., :, None]-cells)*(cols[..., None, :]-cells)
    return ((rows**3).sum(-1) + (cols**3).sum(-1)
            - (cells**3).sum((-2, -1)) + 3*paths.sum((-2, -1)))


def _fixed_terms(x):
    cells = _fixed_cells(x)
    n, p = cells.shape[-2:]
    rows, cols, purity, shift = _fixed_quartic(cells)
    b, h = edge(n, p)
    size = n*p
    gamma = p/n
    cubic = _fixed_cubic(cells, rows, cols)
    alpha = 3*(n+p+2)/(size+8)
    beta = (4*alpha*(n+p+1)-6)/(6*(size+4))
    signed_v = p**3*(cubic-alpha*purity+beta)
    extra = p*b*signed_v/((size+4)*h*gamma**2)
    change = shift*(2*b-1-gamma)/(2*sqrt(gamma)*b)
    return change, shift/h + extra


def fixed_translation(x, center=-1.3298635238):
    """Translation on the standardized fixed-trace scale. Use F(y - result).

    The default center approximates the minimizer in fixed-affine.md.
    The small-sample behavior can be poor. See fixed_minimax.py.
    """
    change, displacement = _fixed_terms(x)
    return displacement + center*change


def fixed_affine(x):
    """Return slope and displacement on the standardized fixed-trace scale.

    For a threshold y use F(slope*y - displacement), where F is the exact
    unconditioned fixed-trace CDF. An equivalent reference draw is
    (y0 + displacement) / slope for y0 drawn from F. See fixed-affine.md.
    """
    change, displacement = _fixed_terms(x)
    return np.maximum(0.5, 1-change), displacement


def correlation_affine(x):
    """Slope and displacement for unit columns, in standardized edge units.

    Use F(slope*y - displacement) with the exact fresh correlation CDF.
    Reuses the two correlation_terms, with no optimization of either parameter.
    See edge-sign-affine.md for assumptions and finite-size limitations.
    """
    first, second = correlation_terms(x)
    n, p = np.shape(x)[-2:]
    b, h = edge(n, p)
    change = first * (h*(2*b-1-p/n)/(2*b*sqrt(p/n)))
    return np.maximum(0.5, 1-change), first+second


def correlation_fourth(x):
    """Star and path terms at order n^(-11/6), in standardized edge units.

    Multiply the sum by minus the TW1 density after using exact deterministic
    pair and triangle coefficients and the centered square in edge-sign-audit.md.
    The path calculation forms the p by p Gram matrix of centered squares.
    """
    x = np.asarray(x, dtype=float)
    if x.ndim < 2 or not np.isfinite(x).all():
        raise ValueError("use finite matrices")
    n, p = x.shape[-2:]
    if min(n, p) < 4:
        raise ValueError("use at least four rows and columns")
    scale = np.max(np.abs(x), axis=-2, keepdims=True)
    if np.any(scale == 0):
        raise ValueError("zero column")
    cells = (x/scale)**2
    cells = cells/cells.sum(axis=-2, keepdims=True)-1/n
    one = cells.sum(-1)
    two = (cells*cells).sum(-1)
    three = (cells**3).sum(-1)
    four = (cells**4).sum(-1)
    triples = (one**3-3*one*two+2*three).sum(-1)
    star = (one**4-6*one**2*two+3*two**2+8*one*three-6*four).sum(-1)
    gram = cells.swapaxes(-2, -1) @ cells
    i = np.arange(p)
    gram[..., i, i] = 0
    sums = gram.sum(-1)
    paths = (sums**2).sum(-1)-(gram*gram).sum((-2, -1))
    paths -= 2*(p-2)*sums.sum(-1)/(n*(n+2)) + 4*triples/(n+4)
    b, h = edge(n, p)
    factor = b/(n*h*(p/n)**2.5)
    return factor*star, factor*2*paths
