"""Exact finite tests for schur-bridge.md. Only the standard library."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, prod

from check_contour import kernels, odd_monomials, pf_ratio, value, ward
from check_exterior import add, apply_field, combine, convert, product, wedge


def times(a, b):
    """Ordinary multiplication in the odd power sums."""
    out = {}
    for u, x in a.items():
        for v, y in b.items():
            add(out, tuple(sorted(u+v)), x*y)
    return out


@lru_cache(None)
def one_part(n):
    if n == 0:
        return {(): F(1)}
    return combine(*((F(2, n), times({(i,): 1}, one_part(n-i)))
                     for i in range(1, n+1, 2)))


def two_parts(i, j):
    return combine((1, times(one_part(i), one_part(j))),
                   *((2*(-1)**k, times(one_part(i+k), one_part(j-k)))
                     for k in range(1, j+1)))


@lru_cache(None)
def schur_q(indices):
    """Pfaffian, decreasing positive parts and possible final zero."""
    if not indices:
        return {(): F(1)}
    return combine(*(((-1)**(j+1), times(two_parts(indices[0], indices[j]),
                                          schur_q(indices[1:j]+indices[j+1:])))
                     for j in range(1, len(indices))))


@lru_cache(None)
def schur_p(word):
    assert len(word) % 2 == 0 and tuple(sorted(set(word))) == word
    return combine((F(1, 2**(len(word)-(0 in word))), schur_q(word[::-1])))


def transform(state, contour=False):
    return combine(*((x*((-1)**sum(w) if contour else 1), schur_p(w))
                     for w, x in state.items()))


def words(bound, first=1):
    yield ()
    for i in range(first, bound+1):
        for v in words(bound-i, i+1):
            yield (i,)+v


def even_words(bound):
    for w in words(bound):
        yield (0,)+w if len(w) % 2 else w


def b_three(state):
    """Explicit leading term, independent of the lower-order field code."""
    out = product({(0, 3): 1, (1, 2): -2}, state)
    for w, c in state.items():
        for i, a in enumerate(w):
            wedge(out, w[:i]+(a+3,)+w[i+1:], c)
    return out


def lower(r, state):
    out = {}
    for w, c in state.items():
        for i, a in enumerate(w):
            if a >= r:
                wedge(out, w[:i]+(a+1-r,)+w[i+1:], c*comb(a, r)*factorial(r))
    return out


def conjugate(r, state):
    """(-1)^r exp(B_3/3) L_r exp(-B_3/3), through one extra commutator."""
    inner = [state]
    for _ in range(r+1):
        inner.append(b_three(inner[-1]))
    out = {}
    for k in range(r+2):
        layer = {}
        for j in range(k+1):
            term = lower(r, inner[j])
            for _ in range(k-j):
                term = b_three(term)
            layer = combine((1, layer), ((-1)**j*comb(k, j), term))
        if k == r+1:
            assert not layer
        out = combine((1, out), (F((-1)**r, 3**k*factorial(k)), layer))
    return out


def check_words(bound):
    n = letters = gauges = 0
    for w in even_words(bound):
        state = {w: 1}
        poly = transform(state, contour=True)
        assert convert(state) == combine(*((a, ward(u)) for u, a in poly.items()))
        # Coefficient on the all-ones power, by the shifted hook formula.
        parts = w[:0:-1] if w and w[0] == 0 else w[::-1]
        top = F(2**(sum(w)-len(parts)), prod(map(factorial, parts)))
        top *= prod(F(i-j, i+j) for i, j in combinations(parts, 2))
        assert schur_p(w)[(1,)*sum(w)] == top
        n += 1
        for r in range((bound-sum(w)+1)//2):
            field = apply_field(r, state)
            leading = {u: x for u, x in field.items() if sum(u) == sum(w)+2*r+1}
            assert transform(leading) == times(schur_p(w), {(2*r+1,): 1})
            letters += 1
            if r:
                assert conjugate(r, state) == field
                gauges += 1
    print(f"Through weight {bound}: {n} words, {letters} leading letters, "
          f"{gauges} full conjugations")


def check_ratios(order):
    tests = 0
    for t in (F(0), F(1, 2), F(1), F(-1)):
        rows, _ = kernels(t, order)  # contour convention, no further sign
        pairs = [None]+[{(a, b): x for (a, b), x in row.items() if a < b}
                        for row in rows[1:]]
        series = [{(): F(1)}]
        for j in range(1, order+1):
            series.append(combine(*((F(i, j), product(pairs[i], series[j-i]))
                                    for i in range(1, j+1))))
        transformed = list(map(transform, series))
        for m in range(9):
            nodes = (2, 5, -1, 7, 3, 11, -4, 8)[:m]
            ratios = pf_ratio(nodes, rows)
            for poly, expected in zip(transformed, ratios):
                assert sum(value(idx, nodes)*x for idx, x in poly.items()) == expected
                tests += 1
    print(f"Through order {order}: {tests} Pfaffian coefficients at sizes 0 to 8")


def w_lower(r, poly, weight):
    """Liu--Yang, eqs. (1)-(2), with t_i = p_i / i. Normal ordering
    keeps created factors separate so no later derivative touches them.
    """
    goal = weight-r+1
    if goal < 0:
        return {}
    terms = {((), u): c for u, c in poly.items()}
    out = {}
    for k in range(1, r+2):
        new = {}
        for (created, rest), c in terms.items():
            power = sum(created)+sum(rest)-weight-(k-1)
            if power:
                add(new, (created, rest), power*c)
            for i in range(1, goal-sum(created)+1, 2):
                add(new, (tuple(sorted(created+(i,))), rest), 2*c)
            for j, i in enumerate(rest):
                add(new, (created, rest[:j]+rest[j+1:]), i*c)
        terms = new
        b = comb(r-1, k-1)+(2*comb(r-1, k-2) if k >= 2 else 0)
        factor = F(factorial(r)*b, 4*factorial(k))
        for (created, rest), c in terms.items():
            if sum(created)+sum(rest) == goal:
                add(out, tuple(sorted(created+rest)), c*factor)
    return out


def check_w(bound=9):
    count = 0
    for w in even_words(bound):
        for r in range(1, 7):
            assert w_lower(r, schur_p(w), sum(w)) == transform(lower(r, {w: 1}))
            count += 1
    print(f"Normal ordered W actions through weight {bound}: {count} comparisons")


def relation(k, poly):
    """T_k acting on monomials (power of s, tuple of odd indices)."""
    out = {}
    for (p, w), c in poly.items():
        def insert(key, a, degree=p):
            add(out, (degree, tuple(sorted(key))), a)
        insert(w+(k+2,), c)
        insert(w+(k,), -c, p+1)
        for i, j in enumerate(w):
            insert(w[:i]+w[i+1:]+(j+k-1,), c*j)
        for j in range(1, k-1, 2):
            insert(w+(j, k-1-j), 2*c)
    return out


def check_relations(bound):
    reductions = pairs = 0
    for w in odd_monomials(bound):
        m = bound-sum(w)
        a = {(0, w): 1}
        for k in range(1, m-1, 2):
            reduced = {}
            for (p, u), c in relation(k, a).items():
                for (b, j), x in ward(u).items():
                    add(reduced, (p+b, j), c*x)
            assert not reduced
            reductions += 1
            for l in range(k+2, m-k-3, 2):
                lhs = combine((1, relation(k, relation(l, a))),
                              (-1, relation(l, relation(k, a))))
                assert lhs == combine((l-k, relation(k+l-1, a)))
                pairs += 1
    print(f"Ward test through weight {bound}: {reductions} relations and {pairs} overlaps")


def controls():
    # Counting the border zero as positive halves the first Schur term.
    assert schur_p((0, 1)) == {(1,): 1}
    assert combine((F(1, 4), schur_q((1, 0)))) != schur_p((0, 1))
    # A repeated zero is zero in the wedge, unlike the padded Q convention.
    assert not product({(0, 1): 1}, {(0, 2): 1})
    # The contour variable represents minus one derivative.
    assert convert({(0, 1): 1}) != ward((1,))
    # Removing the cubic conjugation loses a nonzero vacuum term.
    assert not lower(2, {(): 1}) and apply_field(2, {(): 1})
    # The field on a finite cutoff need not have the full commutator.
    # In weight <= 1, B_1 sends 1 to e_0 e_1 and kills e_0 e_1.
    assert apply_field(0, {(): 1}) == {(0, 1): 1}
    v = apply_field(0, {(0, 1): 1})
    assert v == {(0, 2): 1}
    norm, vacuum = F(1, 2), 1
    forward = F(1, 2)  # squared norm of e_0 e_2
    back = norm**2/vacuum  # squared norm of B_1^* e_0 e_1
    assert (forward-back)/norm == F(1, 2)
    assert (0-back)/norm == F(-1, 2)  # omitting the weight-two layer
    for r, k in combinations(range(5), 2):
        for state in ({(): 1}, {(0, 1): 1}, {(1, 3): 1}):
            comm = combine((1, apply_field(r, apply_field(k, state))),
                           (-1, apply_field(k, apply_field(r, state))))
            assert comm == combine((k-r, apply_field(k+r-1, state)))


def check(bound=13, order=5):
    controls()
    check_w()
    check_words(bound)
    check_relations(bound)
    check_ratios(order)


if __name__ == "__main__":
    check()
