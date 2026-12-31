"""Exact Taylor checks of the reduced wave equation with both defects retained."""
from check_pulled import Q, combine, coordinate, diff, dx, multiply, product, substitute, times_x, wave
from check_wave_solution import scalar


def add(*terms):
    return [combine(*((c, x[i]) for c, x in terms)) for i in range(len(terms[0][1]))]


def delay(x):
    return [{}] + x[:-1]


def test_one(t, phi, f, correct):
    jac = [(r+1)*v for r, v in enumerate(phi)]
    a = [Q(1)] + [t*v for v in phi[:-1]]
    c = [Q(1)] + phi[:-1]
    aa, jj = product(a, a), product(jac, jac)
    err = [x-y for x, y in zip(product(jj, product(phi, c)), aa)]
    F = substitute(f, phi)
    G = substitute([dx(v) for v in f], phi)
    assert multiply(jac, G) == [dx(v) for v in F]
    deriv = [{i-1: i*x for i, x in v.items() if i} for v in F]
    lhs = multiply(aa, deriv)
    correction = delay(multiply(product(aa, diff(jac)), G))
    rhs = add((1, correction), (-2*t, delay(multiply(product(jj, a), G))),
              (-t*t/4, delay(delay(multiply(jj, F)))))
    raw = scalar(t, {(n, i): v for n, row in enumerate(f) for i, v in row.items()})
    defect = [{i: v for (r, i), v in raw.items() if r == n} for n in range(len(phi))]
    assert add((1, lhs), (-1, rhs)) == add(
        (1, [times_x(v) for v in multiply(err, F)]),
        (-1, multiply(jj, substitute(defect, phi))))
    assert (lhs == rhs) == correct
    if correct:
        assert any(correction)  # Dropping the derivative of J must change the answer.


def check(order=6):
    for t in map(Q, [0, "1/101", "1/2", "100/101", 1, -1, 2]):
        phi = coordinate(t, order)[0]
        bad = phi.copy()
        bad[1] += 1
        f = wave(t, order)[0]
        other = [{i+2: Q(i+1, 3)} for i in range(order+1)]
        for p in (phi, bad):
            for g in (f, other):
                test_one(t, p, g, p == phi and g == f)
    print(f"Reduced wave through order {order}: 7 solutions, 21 negative controls, both defects checked")


if __name__ == "__main__":
    check()
