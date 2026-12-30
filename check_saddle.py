"""Exact coefficient audit for the displaced Laguerre circle in wave-saddle.md.

The calculation never imposes the Airy constant terms. Use the existing
ODE recursion only as a comparison after expanding and reducing the integral.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial

from check_exterior import wave


def add(poly, key, value):
    if value:
        poly[key] = poly.get(key, 0) + value
        if not poly[key]:
            del poly[key]


def exponential(log):
    """Exp of a series with zero scalar term, polynomial in x and z."""
    result = [{(0, 0): Q(1)}]
    for j in range(1, len(log)):
        poly = {}
        for k in range(1, j + 1):
            for (p, r), u in log[k].items():
                coeff = u * k / j
                for (q, s), v in result[j-k].items():
                    add(poly, (p+q, r+s), coeff*v)
        result.append(poly)
    return result


@lru_cache(None)
def log_gamma(shift, j):
    """[Z^(-j)] log G_shift(Z) via Bernoulli polynomials."""
    b = []
    for k in range(j+2):
        b.append(shift**k - sum((comb(k+1, i)*v for i, v in enumerate(b)), Q(0))/(k+1))
    return (-1)**(j+1)*b[-1]/(j*(j+1))


@lru_cache(None)
def airy(x_power, z_power):
    """Reduce x^p z^r on the upward Airy line by integration by parts."""
    poly = {z_power: Q(1)}
    for _ in range(x_power):
        nxt = {}
        for k, v in poly.items():
            add(nxt, k+2, v)
            add(nxt, k-1, k*v)
        poly = nxt
    return {k: (-1)**k*v for k, v in poly.items()}


def reduce_airy(poly):
    ans = {}
    for (p, r), coeff in poly.items():
        for k, v in airy(p, r).items():
            add(ans, k, v*coeff)
    return ans


def circle(c, limit, normalize=True):
    """Use delta = 2 sqrt(h). Entries are indexed by delta powers."""
    a, p = 1-c, c*(1-c)
    log = [{} for _ in range(limit+1)]
    for j in range(1, limit+1):
        # Phi' = z^2 / ((1-a delta z)(1+c delta z)), and the two square roots.
        add(log[j], (0, j+3), sum(a**(j-i)*(-c)**i for i in range(j+1))/(j+3))
        add(log[j], (0, j), (a**j + (-c)**j)/(2*j))
        if j % 2:
            k = (j+3)//2
            add(log[j], (k, 0), (a-c)*(-1)**(k+1)*p**(k-2)/(2*k))
        else:
            k = j//2
            add(log[j], (k, 0), (-p)**k/(2*k))
        if j % 3 == 0 and normalize:
            k = j//3
            add(log[j], (0, 0), log_gamma(Q(3, 4), k)*(2*a*a)**k
                - log_gamma(Q(1, 4), k)*(2*c*c)**k)
    return [reduce_airy(poly) for poly in exponential(log)]


def second_profile(f, c):
    # Apply B W V = (X-ell) V - 4 (XV)'' plus the independent
    # Stirling expansion of g. No use of the target b(0)=1.
    tau = 4*c*(1-c)
    log_inv_g = [{} for _ in f]
    for j in range(1, (len(f)-1)//3+1):
        coeff = log_gamma(Q(1, 4), j) - log_gamma(Q(3, 4), j)
        powers = (2*c*c)**j + (2*(1-c)**2)**j
        add(log_inv_g[3*j], (0, 0), coeff*powers)
    inv = exponential(log_inv_g)
    result = []
    for j, poly in enumerate(f):
        ans = dict(poly)
        if j >= 2:
            for k, v in f[j-2].items():
                add(ans, k+2, (1-tau)*v/2)
                add(ans, k-1, -k*v/2)
        if j >= 4:
            for k, v in f[j-4].items():
                add(ans, k+4, -tau**2*v/8)
                add(ans, k+1, tau**2*k*v/8)
        result.append(ans)
    out = [{} for _ in f]
    for i, g in enumerate(inv):
        if g:
            for j in range(len(f)-i):
                for k, v in result[j].items():
                    add(out[i+j], k, g[0, 0]*v)
    return out


def gamma_moments(order):
    """Independent local Gaussian expansion about A=1 of both gamma factors.

    Set A=1+t/sqrt(Z), so the normalized Gaussian variance in t is 1/4.
    A negative phase replaces 1/Z by -1/Z after integrating even powers.
    """
    for m in range(5):
        shift = Q(1, 4) + Q(m, 2)
        log = [{} for _ in range(2*order+1)]
        for k in range(1, 2*order+1):
            log[k][0, k+2] = Q(2*(-1)**(k+1), k+2)
            log[k][0, k] = (m-Q(1, 2)) * (-1)**(k+1) / k
        direct = []
        for j, poly in enumerate(exponential(log)):
            value = sum((w*factorial(k)/(8**(k//2)*factorial(k//2))
                         for (_, k), w in poly.items() if not k % 2), Q(0))
            if j % 2:
                assert value == 0
            else:
                direct.append(value)
        for sign in (-1, 1):
            logs = [{}]
            for k in range(1, order+1):
                coeff = log_gamma(shift, k) if sign == 1 else -log_gamma(1-shift, k)
                logs.append({(0, 0): coeff})
            assert [v.get((0, 0), 0) for v in exponential(logs)] == [
                sign**k*x for k, x in enumerate(direct)]


def wick(c, i, j, order):
    """Contract U^i V^j before diagonalizing the indefinite quadratic form.

    Track powers of y or t by list index and of 1/lambda by dictionary
    key. The matching condition forces the two list indices to coincide.
    """
    a, p = 1-c, c*(1-c)
    ly, lt = [{}], [{}]
    for k in range(1, 6*order+1):
        ly.append({(0, 0): Q(i+j-1, 2)*(-1)**(k+1)/k})
        lt.append({(0, 0): -((j-Q(1, 2))*a**k + (i-Q(1, 2))*(-c)**k)/k})
        if k >= 2:
            ly[k][1, 0] = (a-c)*(-1)**(k+1)/(2*p*p*k)
        if k >= 3:
            lt[k][1, 0] = sum(a**(k-3-s)*(-c)**s for s in range(k-2))/k
    matched = [Q(0)]*(order+1)
    for k, (y, t) in enumerate(zip(exponential(ly), exponential(lt))):
        for (r, _), v in y.items():
            for (s, _), w in t.items():
                power = k - r - s
                assert power >= 0
                if power <= order:
                    matched[power] += factorial(k)*p**k*v*w
    logs = [{}]
    for k in range(1, order+1):
        plus = (2*c*c)**k*log_gamma(Q(1+2*i, 4), k)
        minus = (2*a*a)**k*log_gamma(Q(3-2*j, 4), k)
        logs.append({(0, 0): plus-minus})
    assert matched == [v.get((0, 0), 0) for v in exponential(logs)], (c, i, j)


def run(limit=12):
    # At each delta order j the degree in c is at most j, in both
    # algorithms. The points include the polynomial limits 0 and 1.
    for i in range(limit+1):
        c = Q(i, limit)
        direct = circle(c, limit)
        second = second_profile(direct, c)
        first_ode, second_ode, _ = wave(4*c*(1-c), limit//2)
        for data, ref in [(direct, first_ode), (second, second_ode)]:
            for j, poly in enumerate(data):
                expected = {} if j % 2 else {k: v/4**(j//2) for k, v in ref[j//2].items() if v}
                assert poly == expected, (c, j, poly, expected)
    # Dropping the Stirling amplitude gives a spurious half power except
    # at square shape. The sign of this failure matters.
    for c in (Q(0), Q(1, 4), Q(1, 2), Q(3, 4)):
        assert circle(c, 3, normalize=False)[3].get(0, 0) == (1-2*c)/48
    gamma_moments(10)
    for c in (Q(1, 5), Q(1, 2), Q(4, 5)):
        for i in range(5):
            for j in range(5-i):
                wick(c, i, j, 5)
    print(f"Displaced circle through delta^{limit} at {limit+1} shapes, "
          "four amplitude controls, ten signed gamma expansions and 45 Wick contractions passed")


if __name__ == "__main__":
    run()
