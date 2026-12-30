"""Exact checks for the two real branches of the Laguerre wave transform."""
from fractions import Fraction as Q
from math import comb, factorial, prod

from check_exterior import wave


def rising(a, j):
    return prod((a+i for i in range(j)), start=Q(1))


def choose(a, j):
    return (-1)**j*rising(-a, j)/factorial(j)


def moments(n, p):
    # Direct monomial integration. Remove the common (1-rho)^(-ell/2).
    # Normalize by 2 for odd p, by B for even p, cancelling all gamma factors.
    m, eta, ell = p-1, Q(n-p+1, 2), n+p-1
    parity = m % 2
    scale = (Q(factorial(p//2), 1)/rising(eta, p//2) if not parity else
             Q(factorial(p//2-1), 2)/rising(eta, p//2))
    weight = [scale*(-1)**(m+i)*comb(n-1, m-i)*2**i*rising(eta, i)/factorial(i)
              for i in range(m+1)]
    direct = [sum(w*(-1)**j*comb(m-i, j) for i, w in enumerate(weight))
              for j in range(m+1)]
    # Independently build the retained parity of the product moment series.
    size = m+9
    series = [Q(0)]*size
    series[parity] = Q(1)
    for j in range(parity, size-2, 2):
        series[j+2] = series[j]*(n+j)*(p+j)/((j+1)*(j+2))
    pref = [(-1)**k*choose(Q(ell, 2), k) for k in range(size//2+1)]
    result = [sum(pref[k]*series[j-2*k] for k in range(j//2+1))
              for j in range(size)]
    assert result == direct+[0]*8
    # Compare B times the second component after the same scalar normalization.
    # After removing the common factor the differential rule is
    # 2(1-rho^2) P' + ell rho P.
    deriv = [Q(0)]*(m+2)
    for j, v in enumerate(direct):
        if j:
            deriv[j-1] += 2*j*v
        deriv[j+1] += (ell-2*j)*v
    kappa = (n-p)**2-1
    if n > p:
        actual = [Q(0)]*(m+2)
        for i, w in enumerate(weight):
            for j in range(m-i+2):
                v = ell*comb(m-i, j)
                if kappa:
                    v -= kappa*comb(m-i+1, j)/(2*(eta+i-1))
                actual[j] += w*(-1)**j*v
        if n == p+1:
            # Lost endpoint. Here B=ell. Restore it in the same normalization.
            correction = (-1)**p*(ell if p % 2 else 2)
            assert actual != deriv
            for j in range(p+1):
                actual[j] += correction*(-1)**j*comb(p, j)
        assert deriv == actual
    else:
        assert weight[0] != 0 and kappa == -1 and eta == Q(1, 2)


def add(out, k, v):
    out[k] = out.get(k, 0)+v
    if not out[k]:
        del out[k]


def multiply(a, b, out, scale=1):
    for j, v in a.items():
        for k, w in b.items():
            add(out, j+k, scale*v*w)


def riccati(tau, order):
    # r = g Z/U, without using g or any wave coefficients as inputs.
    r = [{0: Q(1)}]
    for j in range(1, order+1):
        a = {1: {2: 4*(1-tau)}, 3: {0: tau**2}, 4: {2: -tau**4}}.get(j, {})
        for k in range(1, j):
            multiply(r[k], r[j-k], a, -1)
        for k, v in r[-1].items():
            add(a, k-1, -2*k*v)
        if j >= 2:
            for k, v in r[-2].items():
                add(a, k+1, 2*k*v*tau**2)
        r.append({k: v/2 for k, v in a.items() if v})
        assert all((k+j) % 3 == 0 and 0 <= k <= 2*j for k in r[j])
    return r


def stirling(tau, terms):
    # B_j(3/4) from the Bernoulli generating function.
    b = []
    for m in range(2*terms+2):
        total = sum((comb(m+1, i)*v for i, v in enumerate(b)), Q(0))
        b.append(Q(3, 4)**m-total/(m+1))
    # Power sums of the two reciprocal dimensions normalized by their sum.
    p = [Q(2), Q(1)]
    for _ in range(2, 4*terms+1):
        p.append(p[-1]-tau*p[-2]/4)
    logs, g = [Q(0)], [Q(1)]
    for j in range(1, terms+1):
        logs.append(-2*b[2*j+1]*256**j*p[4*j]/(2*j*(2*j+1)))
        g.append(sum(i*logs[i]*g[j-i] for i in range(1, j+1))/j)
    return g


def compare(tau, order, gamma_order):
    r = riccati(tau, 3*gamma_order)
    assert [r[3*j].get(0, 0) for j in range(gamma_order+1)] == stirling(tau, gamma_order)
    # Integrate the log derivative. Store the polynomial after dividing by exp(t^3/3).
    rate, first, second = [], [{0: Q(1)}], []
    for j in range(order+1):
        a = {k: v/2 for k, v in r[j+1].items()}
        if j == 0:
            add(a, 2, tau)
            assert a == {2: 1}
        else:
            for k, v in rate[-1].items():
                add(a, k+2, tau**2*v)
            rhs = {}
            for i in range(1, j):
                multiply(rate[i], first[j-i], rhs)
            multiply(a, first[0], rhs)
            first.append({k+1: v/(k+1) for k, v in rhs.items()})
        rate.append(a)
        q = {}
        for i in range(j+1):
            multiply(r[i], first[j-i], q)
            if i:
                multiply({0: -r[i].get(0, 0)}, second[j-i], q)
        second.append(q)
    # Compare with the independent spatial wave algorithm after t -> -z.
    f, q, _ = wave(tau, order)
    for a, b in ((first, f), (second, q)):
        for j, poly in enumerate(a):
            assert {k: (-1)**k*v for k, v in poly.items()} == b[j]
            assert all((j+k) % 3 == 0 for k in poly)
    g3 = 4-4*tau+tau**2/2
    for data, sign, slope in ((first, 1, g3), (second, -1, tau**2-g3)):
        assert data[1].get(2, 0) == sign*(tau-1)
        assert data[2].get(1, 0) == slope/2


def run():
    for p in range(2, 22):
        for d in (0, 1, 2, 3, 8, 41):
            moments(p+d, p)
    print("120 exact Laguerre transforms with 20 nonzero endpoint controls passed")
    for a in range(13):
        compare(Q(a, 12), 12, 6)
    print("13 rational shapes, two profiles through order 12 and gamma through order 18 passed")


if __name__ == "__main__":
    run()
