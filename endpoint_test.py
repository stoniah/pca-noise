"""Square LOE at the fixed point of x -> x + h*x**2/5.

Optional mpmath diagnostic for (2), (3) and (6) of edge-endpoint.md.
Neither quadrature error nor truncation at a finite right cut is certified.
"""
import mpmath as mp


def defect(size, nodes, upper, digits):
    with mp.workdps(digits):
        v = mp.sqrt(size-mp.mpf("0.5"))
        mu = 4*v**2
        sigma = 2*v*(2/v)**(mp.mpf(1)/3)
        h = (2/v)**(mp.mpf(4)/3)/4
        ell = 2*size-1
        direct = energy = mp.mpf(0)
        for node, weight in zip(*nodes):
            x = upper*(node+1)/2
            j = 1+2*h*x/5
            X = mu+sigma*x*(1+h*x/5)
            # Direct product, with all scalar gamma factors canceled.
            u = mp.sqrt(X)*mp.exp(-X/2)*mp.laguerre(size-1, 0, X)
            product = sigma**2*(ell+1/X)*u**2/(2*X**2)
            direct += weight*x**2*j*product
            # Recompute the wave by recurrence, then integrate the local
            # energy. Here X L'_k = k(L_k-L_{k-1}).
            prev, cur = mp.mpf(0), mp.sqrt(X)*mp.exp(-X/2)
            for k in range(1, size):
                prev, cur = cur, ((2*k-1-X)*cur-(k-1)*prev)/k
            first = (1/X-1)*cur/2+(size-1)*(cur-prev)/X
            second = (1-2*ell/X-1/X**2)*cur/4
            energy += weight*x*sigma*(first**2-cur*second)
        return -upper*direct/20, -upper*energy/10


def run():
    with mp.workdps(55):
        rules = [(mp.gauss_quadrature(n, "legendre"), b, d)
                 for n, b, d in ((48, 16, 32), (88, 30, 50))]
        limit = -mp.airyai(0)**2/50
        print("N    defect/h       relative difference from limit     spread")
        for size in (2, 3, 8, 15, 32, 63, 128, 255):
            values = [v for rule in rules for v in defect(size, *rule)]
            print(size, mp.nstr(values[-1], 12), mp.nstr(values[-1]/limit-1, 6),
                  mp.nstr(max(values)-min(values), 3))
        print("Airy limit", mp.nstr(limit, 16))


if __name__ == "__main__":
    run()
