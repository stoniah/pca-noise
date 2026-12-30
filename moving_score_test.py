"""Cross-check the moving Laguerre score and angular derivative. NumPy/SciPy."""
import numpy as np
from scipy.special import ndtr

from edge_signs import edge


def smooth(s):
    # C^3 step on [0,1] with analytic derivative.
    x = s.clip(0., 1.)
    return (x**4*(35-84*x+70*x*x-20*x**3), 140*x**3*(1-x)**3)


def score(y, n, p):
    b, h = edge(n, p)
    eta = min(b/10, h*1.5)
    top = y[:, :1]
    a, da = smooth((top-b/3)*6/b)
    step, deriv = smooth((top-y)/eta-1)
    q = a*h*(1-step)
    diagonal = a*h*deriv/eta
    diagonal[:, 0] = (da*h*6/b)[:, 0]
    i, j = np.triu_indices(y.shape[1], k=1)
    interaction = ((q[:, i]-q[:, j])/(y[:, i]-y[:, j])).sum(1)
    potential = (q*((abs(n-p)-1)/(2*y)-n/2)).sum(1)
    return q, interaction+potential+diagonal.sum(1)


def probes(rng, n, p, count, eps):
    b, h = edge(n, p)
    sd = 2*np.sqrt(p*(p-1)*(n-1)/(n+2))/n
    alpha = 2/(n*h*sd)
    x = rng.normal(size=(count, n, p))/np.sqrt(n)
    w = x.swapaxes(1, 2) @ x
    d = (x*x).sum(1)
    u = x/np.sqrt(d[:, None, :])
    gram = u.swapaxes(1, 2) @ u
    r = (gram**2).sum(-1)
    s = (r.sum(1)-p-p*(p-1)/n)/sd
    top, v = np.linalg.eigh(gram)
    lam, z = top[:, -1], v[:, :, -1]
    m = lam*(lam-(z*z*r).sum(1))
    yy, vv = np.linalg.eigh(w)
    k = min(n, p)
    y, v = yy[:, ::-1][:, :k], vv[:, :, ::-1][:, :, :k]
    q, log = score(y, n, p)
    # D acts on eigenvalues, B differentiates in each column at fixed radii.
    dv = v*v
    angular = h*(y*y*(dv/d[:, :, None]).sum(1)-y*(dv*r[:, :, None]).sum(1))
    def diff(tangent):
        return (score(y+eps*tangent, n, p)[1]-score(y-eps*tangent, n, p)[1])/(2*eps)
    dl = diff(q)
    bl = diff(angular)
    dw = (v*q[:, None, :]) @ v.swapaxes(1, 2)
    dd = np.diagonal(dw, axis1=1, axis2=2)/d
    dc = dw/np.sqrt(d[:, :, None]*d[:, None, :])-gram*(dd[:, None, :]+dd[:, :, None])/2
    dx = np.einsum("bi,bij,bj->b", z, dc, z)/h
    ds = 2*(dc*gram).sum((1, 2))/sd
    def tests(x0):
        t = -1.25-x0
        return ndtr(t)-.5, np.exp(-t*t/2)/np.sqrt(2*np.pi)
    fx, kx = tests((lam-b)/h)
    fy, ky = tests((y[:, 0]-b)/h)
    dy = q[:, 0]/h
    return np.column_stack((s*kx*dx-(ds+s*log)*fx,
                            s*log*fx/alpha-bl*fx+log*m*kx,
                            log*kx*dx-(dl+log**2)*fx,
                            log*ky*dy-(dl+log**2)*fy,
                            1-dx, bl, ds/alpha))


if __name__ == "__main__":
    for n, p in ((16, 8), (16, 16), (8, 16), (48, 24)):
        def draw(step, batches):
            rng = np.random.default_rng(433644+n)
            return np.vstack([probes(rng, n, p, 128, step) for _ in range(batches)])
        arr = draw(1e-5, 256)
        other = draw(3e-5, 4)
        delta = np.max(np.abs(other-arr[:len(other)]))
        err = arr.std(axis=0, ddof=1)/np.sqrt(len(arr))
        print(n, p, len(arr), "identity z", np.round((arr.mean(0)/err)[:4], 3),
              "rms", np.round(np.sqrt((arr[:, 4:]**2).mean(0)), 4), "step diff", delta, flush=True)
