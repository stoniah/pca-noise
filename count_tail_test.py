"""Numerical stress test for the last-count interpolation obstruction."""
from math import prod

from mpmath import mp


def obstruction(beta, n, m, degree):
    # All log probability bounds are relative to exp(-2 beta n²).
    M = n if beta == 1 else 2*n+1
    v2 = M-mp.mpf('0.5')
    rate = mp.mpf('0.5') if beta == 1 else mp.one
    step = mp.mpf(beta)/2
    shape = n+beta*n*(n-1)//2
    d = 4*m+6*degree+1
    high = 4*d+3
    shift_log_z = [mp.zero]
    for i in range(1, high+1):
        a = i/step
        delta = n*mp.log(step)+mp.loggamma(n+a)-mp.loggamma(a)
        shift_log_z.append(shift_log_z[-1]+delta)

    def packet(alpha):
        offset = 2*alpha+1 if beta == 1 else alpha-1
        ratio = mp.sqrt(1+offset/v2)
        t = mp.root((1+1/ratio)/2, 3)
        wall = rate*v2*(1+ratio)**2
        base = 2*beta*n*n-n*wall-shift_log_z[alpha]
        lower = base+alpha*n*mp.log(wall)
        upper = base+alpha*n*mp.log(wall+mp.mpf(shape+alpha*n)/n)
        assert lower <= upper
        return t, lower, upper

    target, log_lower, _ = packet(high)
    nodes = [packet(2*i+1) for i in range(1, d+1)]
    weights = [(t/target)**(6*degree)*prod((target-v)/(t-v)
               for j, (v, _, _) in enumerate(nodes) if j != i)
               for i, (t, _, _) in enumerate(nodes)]
    norm = sum(map(abs, weights))
    # Test the original shape basis before clearing denominators.
    def basis(t, j, r):
        return t**(4*j)*((2*t**3-1)/t**6)**r

    for j in range(m+1):
        for r in range(degree+1):
            value = mp.fsum(w*basis(t, j, r) for w, (t, _, _) in zip(weights, nodes, strict=True))
            assert abs(value-basis(target, j, r)) < mp.mpf('1e-20')
    log_upper = mp.log(mp.fsum(abs(w)*mp.exp(u) for w, (_, _, u) in zip(weights, nodes, strict=True)))
    gap = log_lower-log_upper
    log_bound = (log_lower+mp.log(-mp.expm1(-gap))-mp.log1p(norm)) if gap > 0 else None
    return mp.log10(norm), gap, log_bound


def run():
    print("beta, order = shape degree, N, log10 interpolation norm, "
          "log separation, log lower bound relative to exp(-2 beta N^2)")
    for beta in (1, 4):
        for m in (1, 3, 5):
            for n in (16, 128, 1024, 8192):
                with mp.workdps(120):
                    first = obstruction(beta, n, m, m)
                with mp.workdps(180):
                    second = obstruction(beta, n, m, m)
                    for a, b in zip(first, second, strict=True):
                        assert (a is None and b is None) or abs(a-b) < mp.mpf('1e-50')
                    print(beta, m, n, *(mp.nstr(x, 6) if x is not None else "inconclusive"
                                        for x in second))


if __name__ == "__main__":
    run()
