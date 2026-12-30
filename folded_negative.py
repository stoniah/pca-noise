"""Folded negative equicorrelation, see folded-negative.md.

All quantities are for a single row except many_row_curve. Use Decimal or
a string for the small eigenvalue, especially at the exponential transition.
"""
from decimal import Decimal as D, localcontext
from math import erf, sqrt
from operator import index
from typing import NamedTuple


class Row(NamedTuple):
    pairs: D
    collision: D
    chi2: D

    def many_row_curve(self, n):
        """Asymptotic TV for growing n and p, not a finite error guarantee."""
        n = index(n)
        if n <= 0:
            raise ValueError("use positive row count")
        return erf(sqrt(float(n*(self.pairs+self.collision)) / 8))


def row(p, lam):
    """Fourth-power sum, same-sign excess and full one-row chi square.

    R has diagonal 1 and off-diagonal -(1-lam)/(p-1).
    The sum over p+1 overlaps is numerical, not interval arithmetic.
    """
    p = index(p)
    lam = D(str(lam))
    if p < 3 or not lam.is_finite() or not 0 <= lam <= 1:
        raise ValueError("use p >= 3 and a smallest eigenvalue in [0,1]")
    if lam == 1:
        return Row(D(0), D(0), D(0))
    with localcontext() as ctx:
        # Keep small changes from identity through the sixth power.
        ctx.prec = max(60, len(lam.as_tuple().digits)+10)
        a = 1-lam
        ctx.prec += 6*max(0, -a.adjusted()) + 3*len(str(p))
        r = a/(p-1)
        pairs = p*(p-1)*r**4/2
        if not lam:
            return Row(pairs, D("Infinity"), D("Infinity"))
        j = (1-r*r)*lam*(2-lam)
        const = (1-r*r)**(p-2)
        same = 1/(const*j).sqrt()
        tr2 = a*a + (p-1)*r*r
        tr4 = a**4 + (p-1)*r**4
        excess = (same-1-tr2/2-tr4/4-tr2**2/8)/(1 << (p-1))
        # Count signed overlaps by Hamming distance, including both endpoints.
        total = D(0)
        mult = 1
        for k in range(p+1):
            total += mult/(const*(j+4*r*r*k*(p-k))).sqrt()
            mult = mult*(p-k)//(k+1)
        return Row(pairs, excess, total/(1 << p)-1)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 70
        for p in (12, 24, 48, 96, 192, 384):
            n = p
            lam = (D(n)/(1 << (p-1)))**2
            s = row(p, lam)
            print(p, "rows and columns, n times (pairs, collision, chi2), asymptotic TV",
                  *(f"{v*n:.8f}" for v in s), f"{s.many_row_curve(n):.8f}")
