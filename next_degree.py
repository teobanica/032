"""One pair past the first omitted generator, with no full walk enumeration."""

from collections import Counter
import sympy as sp

from diamond import normalize, rotations
from square16 import correction_pivots
from verify import tree_degrees


class TreeProfiles(dict):
    """Compute tree-coloring profiles only for refinements that are tested."""
    def __missing__(self, word):
        degrees = tree_degrees(word)
        if degrees is None:
            raise KeyError(word)
        c = Counter({0:1})
        for d in degrees:
            c.update(range(1,d))
        value = tuple(c[j] for j in range(max(c)+1))
        self[word] = value
        return value

    def __contains__(self, word):
        try:
            self[word]
        except KeyError:
            return False
        return True


def second_band(r):
    path = tuple(range(r))
    word = (path+path[::-1])*2
    reps = set()
    for i, a in enumerate(word):
        for insert in ((a,a),(r,r)):
            modified = normalize(word[:i] + insert + word[i:])
            reps.add(min(rotations(modified)))
    missing = {v for w in reps for v in rotations(w)}
    k = 4*r+2
    assert len(reps) == 2*r-1 and len(missing) == k*(2*r-1)
    pivots = correction_pivots(TreeProfiles(),missing)
    x = sp.Symbol("x")
    factored = Counter()
    for pivot,n in pivots.items():
        factored[sp.factor(pivot.as_expr())] += n
    assert factored == {(x-1)**2/(x-2)**2:k*(2*r-2), (x-1)/(x-3):k}
    print(f"s = {r-1}, k = {k}, rotation orbits = {len(reps)}, omitted = {len(missing)}; "
          f"the two pivot multiplicities are {k*(2*r-2)} and {k}.")


if __name__ == "__main__":
    for r in range(3,7):
        second_band(r)
