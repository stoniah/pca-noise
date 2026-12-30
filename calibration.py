"""Numerics for the two-column re-centering limit. Standard library only."""
import math


def peak(ratio):
    """Largest limiting reference tail for variance ratio a/b > 1."""
    if ratio <= 1:
        raise ValueError("the leading variance must be strictly larger")
    return 2 * math.atan(1 / math.sqrt(ratio - 1)) / math.pi


def threshold(alpha):
    if not 0 < alpha < 1:
        raise ValueError("require 0 < level < 1")
    return 1 / math.sin(math.pi * alpha / 2)**2


def limiting_size(ratio, alpha=0.05, steps=4096):
    """Bracket the limiting exhaustive size by left and right rectangle sums.

    Bounds apply to quadrature in exact arithmetic. Floats are used here.
    """
    top = peak(ratio)
    if not 0 < alpha < 1 or steps < 1:
        raise ValueError("invalid level or mesh")
    if alpha >= top:
        return 1., 1.
    angle = math.pi * top / 2
    rates = [0.5 / (1 - ratio * math.sin(angle * j / steps)**2)
             for j in range(1, steps)]

    def root(use_left):
        lo, hi = 0., -2 * math.log(alpha / top) + 1
        for _ in range(48):
            x = (lo + hi) / 2
            total = math.fsum(math.exp(-x * rate) for rate in rates)
            if use_left:
                total += math.exp(-x / 2)
            if top * total / steps > alpha:
                lo = x
            else:
                hi = x
        return math.erfc(math.sqrt((hi if use_left else lo) / 2))

    return root(True), root(False)


def max_draws_size(ratio, draws=19, steps=800):
    """Midpoint estimate for the limiting maximum comparison, |Z| <= 8."""
    if draws < 1 or steps < 1:
        raise ValueError("invalid draw count or mesh")
    top = peak(ratio)
    angle = math.pi * top / 2
    rates = [0.5 / (1 - ratio * math.sin(angle * (j+.5) / steps)**2)
             for j in range(steps)]
    total = 0.
    for i in range(steps):
        x = (8 * (i+.5) / steps)**2
        tail = top * math.fsum(math.exp(-x*t) for t in rates) / steps
        total += math.exp(-x/2) * (1-tail)**draws
    return math.sqrt(2/math.pi) * total * 8 / steps


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    assert 162 < threshold(.05) < 163
    assert peak(162) > .05 > peak(163)
    assert abs(peak(2) - .5) < 1e-14
    print("Variance ratio | maximum tail | limiting size at 5% (numerical bracket)")
    for r in (2, 10, 100, 163):
        lo, hi = limiting_size(r)
        assert .05 < lo <= hi <= 1 and hi - lo < 0.001
        print(f"{r:14d}   {peak(r):.6f}       [{lo:.6f}, {hi:.6f}]")
    estimate = max_draws_size(10)
    assert abs(estimate - max_draws_size(10, steps=400)) < 0.0001
    assert .184 < estimate < .185
    print(f"Ratio ten, maximum of 19, numerical estimate: {estimate:.6f}")
