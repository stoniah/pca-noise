"""Taylor compression diagnostic for the two real components in edge-count-tail.md."""
from mpmath import mp

from saddle_test import laguerre, shape


def probe(p, mode, digits):
    # Take the hardest available finite size p = M.
    with mp.workdps(digits):
        n = shape(p, mode)
        d = n-p
        u, v = mp.sqrt(n-.5), mp.sqrt(p-.5)
        mu = (u+v)**2
        sigma = (u+v)*mp.root(1/u+1/v, 3)
        tau = 4*u*v/mu
        h = mp.root(1/u+1/v, 3)**4/4
        lam = tau*h
        half = mp.mpf(p)/2
        B = 4*mp.exp(mp.loggamma(half+.5)-mp.loggamma(half)
                     +mp.loggamma((n+1)/2)-mp.loggamma(n/2))
        g = B/(2*u*v)
        scale = (1-d)*mp.log(2)/2+mp.loggamma(half+.5)-mp.loggamma(n/2)

        def direct(x):
            X = mu+sigma*x
            c = (-1)**(p-1)*sigma*mp.exp(scale+((d-1)*mp.log(X)-X)/2)
            f = c*laguerre(p-1, d, X)
            fp = sigma*(((d-1)/X-1)*f/2-c*laguerre(p-2, d+1, X))
            q = (n+p-1-(d*d-1)/X)*f/B
            return f, fp, q

        degree = p//8
        f = list(direct(mp.zero)[:2])
        for k in range(degree):
            value = (f[k-1] if k else 0)+(h*f[k-2] if k >= 2 else 0)
            value -= lam**2*(k+.5)**2*f[k]+2*lam*(k+1)**2*f[k+1]
            f.append(value/((k+1)*(k+2)))
        q = []
        for i in range(degree+1):
            value = (1+tau**3*h**3/2)*f[i]+((2-tau)*h*f[i-1] if i else 0)
            q.append(value/g-(lam*q[-1] if i else 0))
        fp = [(i+1)*f[i+1] for i in range(degree+1)]
        out = []
        for a in ('0.025', '0.04', '0.09'):
            t = mp.mpf(a)*mp.root(p, 3)**2
            assert 16*h*t < 1
            worst = mp.zero
            for x in (-1, t, 2*t, 3*t):
                _, left, right = direct(x)
                errors = [abs(mp.polyval(coeff[::-1], x)-val)
                          for coeff, val in ((fp, left), (q, right))]
                worst = max(worst, mp.exp(x)*max(errors))
                if x == t:
                    tail = mp.exp(t)*max(abs(left), abs(right))
            out.extend((mp.log10(worst), mp.log10(tail)))
        return out


if __name__ == "__main__":
    print("M mode log10 Taylor error and tail sample for 0.025, 0.04, 0.09")
    for p in (127, 511, 2047, 4095):
        for mode in (0, 2, 4):
            a = probe(p, mode, 220)
            b = probe(p, mode, 300)
            assert max(abs(x-y) for x, y in zip(a, b, strict=True)) < mp.mpf("1e-12")
            print(p, mode, *(mp.nstr(x, 6) for x in b), flush=True)
