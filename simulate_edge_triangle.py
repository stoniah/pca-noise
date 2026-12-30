"""Size of the cubic correction for unit columns. See edge-triangle.md."""
import numpy as np

from edge_signs import edge


def probes(u):
    """Last two axes of u are n,p. The supplied columns must have unit norm."""
    n, p = u.shape[-2:]
    gamma = p/n
    b, h = edge(n, p)
    gram = u.swapaxes(-1, -2) @ u
    vals, vecs = np.linalg.eigh(gram)
    top = vals[..., -1]
    z = vecs[..., -1]*np.sqrt(top)[..., None]
    r = (gram*gram).sum(-1)
    s = ((gram @ gram)*gram).sum(-1)
    M = top**2-(r*z**2).sum(-1)
    bracket = (12*(top**3-(s*z**2).sum(-1))
               - 24*(1+gamma-2/n)*M)
    # Subtract all terms with repeated labels in tr[(UU' - gamma I)^3].
    trace2 = r.sum(-1)-p*gamma
    trace3 = s.sum(-1)-3*gamma*r.sum(-1)+2*p*gamma**2
    tri = (trace3-p*(1-3/n+2/n**2)
           - 3*(1-2/n)*(trace2-p*(1-1/n)))
    off = gram-np.eye(p)
    kernel = n*off*(off**2-3/(n+4))
    cubic = (z[..., :, None]*kernel*z[..., None, :]).sum((-2, -1))
    row = np.sqrt(n)*((r-1-(p-1)/n)*z**2).sum(-1)
    return np.stack((bracket/(36*b*gamma), (top-b)/h,
                     n*h*tri/(6*b*gamma), cubic, row), axis=-1)


def run():
    rng = np.random.default_rng(945228)
    print("shape count | gradient ratio (SE) | direct minus gradient (SE)"
          " | RMS cubic | RMS diagonal")
    for n, p, count in [(16, 8, 32000), (32, 16, 20000), (64, 32, 9000),
                        (128, 64, 3600), (256, 128, 1200), (512, 256, 360),
                        (128, 128, 1000), (64, 128, 1000)]:
        blocks = []
        batch = max(4, min(256, 1000000//(n*p)))
        for start in range(0, count, batch):
            x = rng.standard_normal((min(batch, count-start), n, p))
            blocks.append(probes(x/np.linalg.norm(x, axis=1, keepdims=True)))
        g, y, t, k, d = np.concatenate(blocks).T
        delta = (y-y.mean())*(t-t.mean())*count/(count-1)-g

        def summary(v):
            return f"{v.mean():.5f} ({v.std(ddof=1)/np.sqrt(count):.5f})"

        print(f"{n}x{p} {count} | {summary(g)} | {summary(delta)}"
              f" | {np.mean(k*k)**0.5:.5f} | {np.mean(d*d)**0.5:.5f}",
              flush=True)


if __name__ == "__main__":
    run()
