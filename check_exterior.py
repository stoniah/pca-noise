"""Exact exterior reduction of real Wishart corrections. Standard Python."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import factorial, prod


def add(out, key, value):
    out[key] = out.get(key, 0)+value
    if not out[key]:
        del out[key]


def combine(*terms):
    out = {}
    for coeff, data in terms:
        for i, a in data.items():
            add(out, i, coeff*a)
    return out


def dx(v):
    return {i+1: a for i, a in v.items()}


def times_x(v, power=1):
    for _ in range(power):
        out = {}
        for i, a in v.items():
            add(out, i+2, a)
            if i:
                add(out, i-1, -i*a)
        v = out
    return v


def wedge(out, indices, value):
    if len(set(indices)) != len(indices):
        return
    sign = (-1)**sum(i > j for i, j in combinations(indices, 2))
    add(out, tuple(sorted(indices)), sign*value)


def product(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            wedge(out, i+j, x*y)
    return out


def pair(a, b):
    return product({(i,): x for i, x in a.items()}, {(j,): y for j, y in b.items()})


def divide(data):
    # Divide a skew polynomial by z+y. Zero remainder is essential.
    work, result = {}, {}
    for (i, j), v in data.items():
        work[i, j], work[j, i] = v, -v
    while work:
        i, j = max(work)
        assert i > 0, work
        v = work.pop((i, j))
        result[i-1, j] = v
        add(work, (i-1, j+1), -v)
    assert all(result[j, i] == -v for (i, j), v in result.items())
    return {(i, j): v for (i, j), v in result.items() if i < j}


@lru_cache(None)
def move(r, i):
    return dx(times_x({i: 1}, r))


@lru_cache(None)
def base(r):
    # Variation of the undisturbed Airy kernel.
    w = divide(combine((1, pair(move(r, 0), {1: 1})),
                       (1, pair({0: 1}, move(r, 1))),
                       (r, base(r-1) if r else {})))
    assert {j: v for (i, j), v in w.items() if i == 0} == move(r, 0)
    top = {(i, j): v for (i, j), v in w.items() if i+j >= 2*r+1}
    assert top == {(i, 2*r+1-i): 2*(-1)**i if i else 1 for i in range(r+1)}
    return w


def apply_field(r, data):
    out = product(base(r), data)
    for indices, value in data.items():
        for pos, index in enumerate(indices):
            for j, c in move(r, index).items():
                wedge(out, indices[:pos]+(j,)+indices[pos+1:], c*value)
    return out


def parts(n, least=1):
    if n == 0:
        yield ()
    for i in range(least, n+1, 2):
        for rest in parts(n-i, i):
            yield (i,)+rest


@lru_cache(None)
def field_word(word):
    if not word:
        return {(): 1}, {(0, 0): 1}
    r = (word[0]-1)//2
    state, op = field_word(word[1:])
    new = {}
    for (p, k), c in op.items():
        if p:
            add(new, (p+r-1, k), c*p)
        add(new, (p+r, k+1), c)
    return apply_field(r, state), new


def dot(a, b):
    if len(a) > len(b):
        a, b = b, a
    return sum(Q(x*b[i], 2**(len(i)-(0 in i))) for i, x in a.items() if i in b)


@lru_cache(None)
def basis(n):
    rows = []
    for word in parts(n):
        state, op = field_word(word)
        top = {i: x for i, x in state.items() if sum(i) == n}
        assert max(map(sum, state)) == n
        norm = prod(Q(m, 2)**word.count(m)*factorial(word.count(m)) for m in set(word))
        assert dot(top, top) == norm and norm > 0
        assert all(not dot(top, other[0]) for other in rows)
        rows.append((top, norm, state, op))
    return rows


def convert(data):
    op = {}
    while data:
        n = max(map(sum, data))
        for top, norm, state, word_op in basis(n):
            factor = dot(top, data)/norm
            if factor:
                data = combine((1, data), (-factor, state))
                op = combine((1, op), (factor, word_op))
        assert not data or max(map(sum, data)) < n
    return op


def wave(t, order):
    # Solve the Laguerre ODE in derivatives of Ai. Set p_j(0)=0 for j>0.
    f = [{0: Q(1)}]
    for j in range(1, order+1):
        a, b = f[-1], f[-2] if j > 1 else {}
        rhs = combine((1, times_x(a, 2)), (-2*t, times_x(dx(dx(a)))), (-2*t, dx(a)),
                      (-t*t, times_x(dx(dx(b)), 2)), (-2*t*t, times_x(dx(b))), (-t*t/4, b))
        f.append({i+1: v/(i+1) for i, v in rhs.items()})
    # Expand W before the scalar gamma normalization.
    q, gamma = [], []
    for j in range(order+1):
        tmp = dict(f[j])
        for r in range(j):
            tmp = combine((1, tmp), (2*(1-t)*(-t)**r, times_x(f[j-r-1], r+1)))
        for r in range(j-2):
            tmp = combine((1, tmp), (t**3/2*(-t)**r, times_x(f[j-r-3], r)))
        gamma.append(tmp.get(0, 0))
        assert j % 3 == 0 or not gamma[j]
        q.append(combine((1, tmp), *((-gamma[r], q[j-r]) for r in range(1, j+1))))
    return f, q, gamma


def corrections(t, order):
    if not isinstance(t, (int, Q)):
        raise TypeError('use an exact rational aspect parameter')
    t = Q(t)
    f, q, gamma = wave(t, order)
    if order >= 3:
        # First scalar term from Stirling's formula.
        assert gamma[3] == 4*(1-t+t*t/8), gamma
    data = [None]
    exp = [{(): Q(1)}]
    for j in range(1, order+1):
        rhs = combine(*((1, pair(q[r], dx(f[j-r]))) for r in range(j+1)))
        data.append(divide(rhs))
        assert {k: v for (i, k), v in data[j].items() if not i} == f[j]
        exp.append(combine(*((Q(r, j), product(data[r], exp[j-r])) for r in range(1, j+1))))
        op = convert(exp[j])
        assert all(1 <= k <= 2*j and (2*p+k-2*j) % 3 == 0 for p, k in op)
        assert op.get((0, 2*j), 0) == ((t-3)/5)**j/factorial(j)
        # One free count derivative at zero must recover the integrated wave.
        primitive = combine(*((c, times_x({k-1: 1}, p)) for (p, k), c in op.items()))
        assert f[j] == dx(primitive)
        yield op


# Fingerprints of independent substitutions into Bornemann III, Table 2
# https://sigma-journal.com/2026/047/sigma26-047.pdf#page=5
# For tau=0,1/4,...,1 take all nonzero terms c*s^p*F^(k) in orders 1..4.
# Sort by (order-1,p,k) and serialize reduced rational c as below.
PUBLISHED = (
    "87c566f63eaa79ca8d86387dc6b258d8f45d9253c04ab687e425e030da9c54a3",
    "3ad931f2ba68e8eb778e4a6c1aa2d7cf96c5fa114e350f1cb0cfc821f69af8ba",
    "6d0d0d833692d3ccd2699d607c44170a4d3b04e6d16f787bff1bf5d822e79749",
    "717475b5017699bef78f66f67a3fa95f0e1d8a6f0d399a24106a63dea52a6ee6",
    "a85e46b5f69aa45204b7e71285911be798c5a6d642f5f1721dcbfee28c39f2fd",
)


def transform_check(tau, order=9):
    # Check the formal transformed differential system (4) without using
    # the skew quotient. After removing exp(t^3/3), d/dt acts by M on z=-t.
    f, q, g = wave(tau, order)

    def defect(v, j):
        e = v[j-2] if j >= 2 else {}
        b = v[j-1] if j else {}
        return combine((1, v[j]), (2, times_x(b)), (-2*tau, dx(dx(b))),
                       (-2*tau**2, dx(dx(times_x(e)))))

    for j in range(order+1):
        assert defect(f, j) == combine(*((g[r], q[j-r]) for r in range(j+1)))
        left = combine(*((g[r], defect(q, j-r)) for r in range(j+1)))
        right = combine((1, f[j]), (4*(1-tau), dx(dx(f[j-1])) if j else {}),
                        (tau**2, f[j-3] if j >= 3 else {}),
                        (-tau**4, dx(dx(f[j-4])) if j >= 4 else {}))
        assert left == right
        mixed = {}
        for r in range(j+1):
            for i, u in f[r].items():
                for k, v in q[j-r].items():
                    if (i+k) % 2 == 0:
                        add(mixed, i+k, 2*(-1)**k*u*v)
        assert mixed == ({} if j else {0: 2})


def test():
    from hashlib import sha256
    for i in range(10):
        transform_check(Q(i, 9))
    print("Transform equations and conservation passed through order nine")
    for i, expected in enumerate(PUBLISHED):
        ops = corrections(Q(i, 4), 4)
        row = [(j, p, k, str(v)) for j, a in enumerate(ops) for (p, k), v in sorted(a.items())]
        assert sha256(repr(row).encode()).hexdigest() == expected
    print("All four published orders matched at five rational aspect parameters")
    fifth = list(corrections(Q(1), 5))[-1]
    assert len(fifth) == 27
    assert fifth[0, 10] == Q(-2, 5)**5/factorial(5)
    print("Exterior basis through weight 25 and square order-five slope passed")


if __name__ == "__main__":
    test()
