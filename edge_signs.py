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


def fixed_shift(x):
    """Predicted conditional quantile displacement for the largest eigenvalue
    of p X.T X / ||X||_F^2 in eigenvalue units. White real Gaussian reference.
    """
    x = np.asarray(x, dtype=float)
    n, p = x.shape[-2:]
    b, _ = edge(n, p)
    scale = np.max(np.abs(x), axis=(-2, -1), keepdims=True)
    if np.any(~np.isfinite(scale)) or np.any(scale == 0):
        raise ValueError("use finite matrices with positive Frobenius norm")
    cells = (x/scale)**2
    cells /= cells.sum(axis=(-2, -1), keepdims=True)
    purity = ((cells.sum(-1)**2).sum(-1) + (cells.sum(-2)**2).sum(-1)
              - (cells**2).sum((-2, -1)))
    size = n*p
    mean = (n+p+1)/(size+2)
    variance = (4*(n-1)*(p-1)*(n+2)*(p+2)
                / ((size+2)**2*(size+4)*(size+6)))
    return 4*b*sqrt(p/n)*(purity-mean)/(p*(size+2)*variance)
