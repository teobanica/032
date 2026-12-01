"""Exact calculation over Q(x) for the square-commuting group at degree 16."""

from collections import Counter, defaultdict
from functools import lru_cache
from math import prod

import sympy as sp
from sympy.polys.fields import field
from diamond import census, inverse_column, normalize, rotations


def correction_pivots(profiles, omitted):
    omitted = sorted(omitted)
    index = {word:i for i, word in enumerate(omitted)}
    unseen = set(range(len(omitted)))
    orbits = []
    while unseen:
        orbit = list(dict.fromkeys(index[w] for w in rotations(omitted[min(unseen)])))
        unseen.difference_update(orbit)
        orbits.append(orbit)

    rows = defaultdict(list)
    for orbit in orbits:
        column = inverse_column(omitted[orbit[0]], profiles)
        for t, j in enumerate(orbit):
            for word, c in column.items():
                rows[normalize(word[t:]+word[:t])].append((j,c))
    coefficients = defaultdict(Counter)
    for word, row in rows.items():
        for i, a in row:
            for j, b in row:
                coefficients[i,j][profiles[word]] += a*b

    ring, x = field("x", sp.QQ)
    @lru_cache(None)
    def weight(p):
        return prod(((x-j)**e for j,e in enumerate(p)), start=ring.one)

    matrix = [{} for _ in omitted]
    for (i,j), parts in coefficients.items():
        val = sum((c*weight(profiles[omitted[j]])/weight(p)
                   for p,c in parts.items() if c), ring.zero)
        if val:
            matrix[i][j] = val

    # Process rotation orbits together. Among independent orbits, prefer a
    # sparse pivot so the intermediate matrices stay small.
    def order(orbit):
        i = orbit[0]
        return (len(set(orbit).intersection(matrix[i]))-1, len(matrix[i]),
                -max(omitted[i]), i)

    @lru_cache(None)
    def eliminate(value, left, right, pivot):
        return value-left*right/pivot

    tally = Counter()
    while orbits:
        orbit = min(orbits, key=order)
        orbits.remove(orbit)
        for j in orbit:
            pivot = matrix[j][j]
            tally[pivot] += 1
            neighbors = [i for i in matrix[j] if i != j]
            for i in neighbors:
                left = matrix[i].pop(j)
                for h in neighbors:
                    val = eliminate(matrix[i].get(h,ring.zero), left, matrix[j][h], pivot)
                    if val:
                        matrix[i][h] = val
                    else:
                        matrix[i].pop(h,None)
            matrix[j].clear()
    return tally


if __name__ == "__main__":
    profiles, omitted, roots = census(16, 2)
    assert (len(profiles),len(omitted)) == (69331,1052)
    pivots = correction_pivots(profiles, omitted)
    factors = Counter()
    for pivot, multiplicity in pivots.items():
        p,q = sp.cancel(pivot.as_expr()).as_numer_denom()
        for poly, sign in ((p,1),(q,-1)):
            constant, terms = sp.factor_list(poly)
            assert constant == 1
            for factor,e in terms:
                factors[factor] += sign*e*multiplicity
    x = sp.Symbol("x")
    assert {factor:e for factor,e in factors.items() if e} == {
        x-1:1704, x-2:-1352, x-3:-328, x-4:-24}
    roots.update({1:1704,2:-1352,3:-328,4:-24})
    print("k = 16, tree walks = 69331, omitted = 1052, exact rational pivots =",
          sum(pivots.values()))
    print("Correction exponents at 1, 2, 3, 4:", [factors[x-i] for i in range(1,5)])
    print("Full exponents at 0 through 7:", [roots[i] for i in range(8)])
