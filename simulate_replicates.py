"""Spherical Gaussian calibration study. Run with NumPy and one BLAS thread."""
import numpy as np

from replicates import ReplicateNoise


def frame(r, s):
    if s == 0:
        return np.eye(r), 1+.45*(-1.)**np.arange(r)
    u, profile = [], []
    for block in range(0, r, 2*s):
        for i in range(s):
            for j in range(s):
                for sign in (-1, 1):
                    row = np.zeros(r)
                    row[block+i], row[block+s+j] = 1, sign
                    u.append(row/np.sqrt(2*s))
                    profile.append(1+.45*sign*(-1)**(i*j))
    return np.array(u), np.array(profile)


def run(s, seed, r=96, k=16, trials=4000):
    u, profile = frame(r, s)
    fit = ReplicateNoise(u, k)
    t = fit.t
    cov = (u.T*profile) @ u
    target = np.sum((cov-np.eye(r))**2)/r
    ref_rng, null_rng, alt_rng = [np.random.default_rng(s) for s in
                                  np.random.SeedSequence(seed).spawn(3)]
    mean = np.zeros((r, 1))
    mean[0] = 20

    def draw(rng, v, count):
        stats = []
        for start in range(0, count, 50):
            x = np.sqrt(v)[None, :, None]*rng.normal(size=(min(50, count-start), len(u), k))
            z = u.T @ x+mean
            _, h, scale = fit.estimates(u @ z)
            a = (z[..., ::2]-z[..., 1::2])/np.sqrt(2)
            gram = a.swapaxes(-1, -2) @ a
            norm = np.diagonal(gram, axis1=1, axis2=2)
            unstructured = gram**2-norm[:, :, None]*norm[:, None, :]/r
            direct = (unstructured.sum(axis=(1, 2))-np.trace(unstructured, axis1=1, axis2=2))
            direct /= r*t*(t-1)
            stats.append(np.stack((h/scale**2, direct/scale**2, h, direct), axis=1))
        return np.vstack(stats)

    ref = draw(ref_rng, np.ones(len(u)), 19999)
    thresholds = np.sort(ref[:, :2], axis=0)[-1000]
    print("s", s, "H", round(target, 6), "dimension", round(fit.dimension, 3),
          "fourth bound cutoff", round(fit.cutoff(), 5))
    for label, rng, v in (("null", null_rng, np.ones(len(u))), ("alt", alt_rng, profile)):
        sample = draw(rng, v, trials)
        print(label, "counts", np.sum(sample[:, :2] > thresholds, axis=0),
              "unscaled mean", sample[:, 2:].mean(axis=0).round(5),
              "sd", sample[:, 2:].std(axis=0).round(5))
        if label == "null":
            expected = np.sqrt(8*np.array([fit.dimension, r*(r+1)/2-1])/(r*r*t*(t-1)))
            assert np.allclose(sample[:, 2:].std(axis=0), expected, rtol=.08)


def unequal_scales(trials=2000):
    rng, gauss, rotate = [np.random.default_rng(s) for s in
                          np.random.SeedSequence(8017).spawn(3)]
    r, k = 32, 16
    test = ReplicateNoise(np.eye(r), k)
    sd = np.sqrt([3.]*4+[1/3]*12)
    for v in (np.ones(r), 1+.45*(-1.)**np.arange(r)):
        counts = np.zeros(2, dtype=int)
        for _ in range(trials):
            y = np.sqrt(v[:, None])*rng.normal(size=(r, k))*sd
            counts += np.array([test.rotation_pvalue(y, rng=rotate, draws=99),
                                test.gaussian_pvalue(y, rng=gauss, draws=99)]) <= .05
        print("unequal scales, H", np.var(v), "rotated, equal-scale reference", counts)


if __name__ == "__main__":
    for j in (0, 2, 4):
        run(j, 9310+j)
    unequal_scales()
