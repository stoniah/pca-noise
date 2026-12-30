"""Cross-check the disconnected-support optimization and bounded sign bias."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import prod

from bounds import cactus_bound, disconnected_bound, exact_bound


def check_blocks():
    # A signed all-ones 2x2 square has squared norm 4 or 2, depending
    # on parity. Scale the two squares to try every ordering of both pairs.
    for d1,d2 in product([0,1],repeat=2):
        attainable = [Q(0)]*5
        for scale in [Q(1,4), Q(1,2), Q(3,4), Q(1), Q(3,2), Q(2), Q(3)]:
            scores = {(i,j): max(i,scale*j) for i,j in product([2,4],repeat=2)}
            tails = {pair: sum(s >= v for s in scores.values()) for pair,v in scores.items()}
            law = [pair for pair in scores if
                   (not d1 or pair[0]==4) and (not d2 or pair[1]==4)]
            for k in range(5):
                probability = Q(sum(tails[p] <= k for p in law),len(law))
                attainable[k] = max(attainable[k],probability)
        for k,risk in enumerate(attainable):
            assert risk == disconnected_bound([(1,d1),(1,d2)],Q(k,4))
    assert disconnected_bound([(1,1),(1,0)],Q(1,4)) == 0
    assert exact_bound(2,1,Q(1,4)) == Q(1,2)
    print("Disconnected formula passed for all two-square masks and cutoffs")


def check_optimizer():
    cases = 0
    small = [(r, d) for r in range(3) for d in range(r + 1)]
    for data in product(small, repeat=3):
        profiles = []
        grids = [range(1 + (1 << r)) for r, _ in data]
        for ks in product(*grids):
            tail = 1 - prod(1 - Q(k, 1 << r) for k, (r, _) in zip(ks, data))
            risk = 1 - prod(1 - min(1, Q(k, 1 << (r - d)))
                            for k, (r, d) in zip(ks, data))
            profiles.append((tail, risk))
        for i in range(17):
            alpha = Q(i, 16)
            expected = max(risk for tail, risk in profiles if tail <= alpha)
            assert disconnected_bound(list(data), alpha) == expected
            cases += 1
    print(f"Disconnected optimizer passed {cases} direct comparisons")


def law(biases, cycles):
    # Directly enumerate raw signs, accumulating exact class probabilities.
    probabilities = Counter()
    for signs in product([1,-1],repeat=len(biases)):
        key = tuple(prod(signs[i] for i in cycle) for cycle in cycles)
        probabilities[key] += prod((1+s*b)/2 for s,b in zip(signs,biases))
    assert sum(probabilities.values()) == 1
    return sorted(probabilities.values(),reverse=True)


def check_bias():
    # Two four-cycles with no edges in common plus one further fair chord.
    cycles = [[0,1,2,3],[4,5,6,7],[0,1,4,8]]
    caps = [Q(1,2)]*4 + [Q(1,3)]*4 + [Q(0)]
    products = [Q(1,16),Q(1,81)]
    sharp = law(caps,cycles)
    mixed = law([(-1)**i * q * (Q(1,2) if i%3==0 else 1)
                 for i,q in enumerate(caps)],cycles)
    for k in range(9):
        assert sum(mixed[:k]) <= sum(sharp[:k]) == cactus_bound(3,products,Q(k,8))
        assert cactus_bound(3,[Q(1),Q(1)],Q(k,8)) == exact_bound(3,2,Q(k,8))
    # K2,3 has overlapping cycles. Its nonempty even subgraphs are the
    # three rectangles, not independent pair products of a cycle basis.
    theta = [[0,1,3,4],[1,2,4,5]]
    for a in range(6):
        b = Q(a,5)
        assert law([b]*6,theta)[0] == (1+3*b**4)/4
    print("Bounded-bias probabilities passed for disjoint and overlapping cycles")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled")
    check_blocks()
    check_optimizer()
    check_bias()
