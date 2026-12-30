"""Compare the Lean list reduction with the sorted Python recurrence."""
from collections import Counter
from subprocess import PIPE, run

from check_contour import ward


def words(bound):
    """Every ordered composition into positive odd parts up to bound."""
    yield ()
    for i in range(1, bound+1, 2):
        for rest in words(bound-i):
            yield (i,)+rest


def compare(bound=14):
    inputs = list(words(bound))
    encoded = [",".join(str(a//2) for a in w) for w in inputs]
    result = run(["lake", "env", "lean", "-DwarningAsError=true", "--run",
                  "CheckDescent.lean", *encoded], check=True, text=True, stdout=PIPE)
    count = different = 0
    for w, row in zip(inputs, result.stdout.splitlines(), strict=True):
        terms = [tuple(map(int, term.split(","))) for term in row.split(";")]
        count += len(terms)
        total = Counter()
        top = []
        for c, p, k in terms:
            total[p, k] += c
            if 2*p+k == sum(w):
                top.append((c, p, k))
        assert top == [((-1)**len(w), (sum(w)-len(w))//2, len(w))]
        # Lean picks the first reducible factor. Python picks the largest
        # and sorts the arguments again after each move.
        first = next((v for v in w if v > 1), 1)
        different += first != max(w, default=1)
        collected = {key: c for key, c in total.items() if c}
        assert collected == ward(tuple(sorted(w))), (w, collected)

    # The hit on P₁ and the pair from P₅ can each change the operator.
    assert ward((1, 3)) == {(1, 2): 1, (0, 1): 1}
    assert ward((5,)) == {(2, 1): -1, (0, 2): -2}
    assert ward((3, 3)) == {(2, 2): 1, (1, 1): 4}
    print(f"Lean vs Python: {len(inputs)} ordered words, {count} summands, "
          f"{different} different initial exponents")


if __name__ == "__main__":
    compare()
