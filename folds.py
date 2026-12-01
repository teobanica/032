"""Local folds and an exact comparison with independent Gram minors."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
from math import prod

from sympy import QQ
from sympy.polys.fields import field

from diamond import census, depth, inverse_column, normalize, rotations

field_x, x = field("x", QQ)


def decode(word):
    parent = [-1]
    vertex = 0
    route = []
    for edge in word:
        route.append(vertex)
        if edge + 1 == len(parent):
            parent.append(vertex)
        far = edge + 1
        near = parent[far]
        if vertex not in (near, far):
            raise ValueError("Not a tree walk")
        vertex = near + far - vertex
    if vertex:
        raise ValueError("Walk did not close")
    return route, parent


def stars(parent):
    result = [[] for _ in parent]
    for e, v in enumerate(parent[1:]):
        result[v].append(e)
        result[e+1].append(e)
    return result


def fold_factor(word, stage):
    """Polynomial for one allowed nonempty diagram, with no census or Gram matrix."""
    if not word:
        return field_x.one
    word = normalize(word)
    route, parent = decode(word)
    if depth(route, parent) > stage:
        raise ValueError("Diagram omitted at this stage")
    factor = x
    for star in stars(parent):
        for j, f in enumerate(star[1:], 1):
            allowed = 0
            for e in star[:j]:
                folded = normalize(tuple(e if c == f else c for c in word))
                times, tree = decode(folded)
                allowed += depth(times, tree) <= stage
            factor *= x - allowed
    return factor


def signature(word):
    """Cyclic equality tests for aa and abba, allowing a=b."""
    k = len(word)
    return tuple(int(word[i] == word[(i+1) % k]) +
                 2*int(word[i] == word[(i+3) % k] and
                       word[(i+1) % k] == word[(i+2) % k]) for i in range(k))


def single_splits(word, profiles, omitted):
    """Enumerate all retained diagrams with one more block mapping onto word."""
    for e in range(max(word)+1):
        positions = [t for t, f in enumerate(word) if f == e]
        for n in range(2, len(positions), 2):
            for part in combinations(positions[1:], n):
                split = list(word)
                for p in part:
                    split[p] = max(word)+1
                finer = normalize(split)
                if finer in profiles and finer not in omitted:
                    yield finer, (positions[0], part[0])


@lru_cache(None)
def monomial(exponents):
    return prod(((x-i)**n for i, n in enumerate(exponents) if n), start=field_x.one)


def correction(omissions, profiles, allowed):
    columns = [inverse_column(w, allowed) for w in omissions]
    matrix = []
    for left in columns:
        row = []
        for beta, right in zip(omissions, columns):
            terms = Counter()
            for word, c in left.items():
                if word in right:
                    terms[profiles[word]] += c*right[word]
            row.append(sum((c*monomial(profiles[beta])/monomial(p)
                            for p,c in terms.items() if c), field_x.zero))
        matrix.append(row)
    result = field_x.one
    for i, row in enumerate(matrix):
        pivot = row[i]
        assert pivot   # Positive definite at large positive integers, up to diagonal scaling.
        result *= pivot
        for other in matrix[i+1:]:
            if other[i]:
                scale = other[i]/pivot
                for j in range(i+1, len(row)):
                    other[j] -= scale*row[j]
    return result


def check_degree(k, s):
    profiles, missing, _ = census(k,s)
    omitted = set(missing)
    sectors = defaultdict(list)
    for word in omitted:
        sectors[signature(word)].append(word)
    checked = {}
    local = defaultdict(lambda: defaultdict(set))
    # Enumerate refinements once per orbit. Retain the actual first-encounter
    # order at each rotation, and independently tally all forbidden folds.
    remaining = set(omitted)
    while remaining:
        w = min(remaining)
        orbit = rotations(w)
        remaining.difference_update(orbit)
        for v,(i,j) in single_splits(w,profiles,omitted):
            for h,vr in enumerate(rotations(v)):
                pair = tuple(sorted((vr[(i-h) % k], vr[(j-h) % k])))
                local[signature(vr)][vr].add(pair)
                assert signature(vr) == signature(orbit[h])
    totals = Counter()
    for mask, omissions in sectors.items():
        key = min(mask[h:]+mask[:h] for h in range(k))
        if key not in checked:
            class Sector:
                def __contains__(self, word):
                    return word in profiles and signature(word) == mask
            checked[key] = correction(sorted(omissions), profiles, Sector())
        exponents = [0]*k
        for v, lost in local[mask].items():
            _, parent = decode(v)
            counted = 0
            for star in stars(parent):
                for j, f in enumerate(star):
                    count = sum((e,f) in lost for e in star[:j])
                    if count:
                        exponents[j] -= 1
                        exponents[j-count] += 1
                        counted += count
            assert counted == len(lost)
        assert monomial(tuple(exponents)) == checked[key]
        totals.update({i:n for i,n in enumerate(exponents) if n})
    assert not (set(local)-set(sectors))
    print("stage", s, "degree", k, "retained", len(profiles)-len(omitted),
          "omitted", len(omitted), "sector orbits", len(checked),
          "correction exponents", dict(sorted(totals.items())), flush=True)
    return totals


if __name__ == "__main__":
    for stage, last in ((2,18),(3,18)):
        for degree in range(4*(stage+1), last+1, 2):
            check_degree(degree,stage)
