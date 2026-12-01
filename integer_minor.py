"""Exact complementary minors by integer interpolation and a unimodular basis."""
from collections import defaultdict
from functools import lru_cache
from math import prod
import os


def det_integer(matrix):
    """Fraction-free elimination at a positive-definite specialization."""
    n = len(matrix)
    previous = 1
    for i in range(n - 1):
        row = matrix[i]
        pivot = row[i]
        for j in range(i + 1, n):
            other = matrix[j]
            off = other[i]
            for k in range(i + 1, j + 1):
                other[k] = (pivot * other[k] - off * matrix[k][i]) // previous
        previous = pivot
    return matrix[-1][-1] if n else 1


@lru_cache(maxsize=1)
def native_determinant():
    import ctypes
    from pathlib import Path
    library = ctypes.CDLL(str(Path(__file__).with_name('bareiss.so').resolve()))
    function = library.equal_determinant
    function.argtypes = [ctypes.c_uint, ctypes.POINTER(ctypes.c_char_p), ctypes.c_char_p]
    return function


def matches_determinant(matrix, target):
    if len(matrix) < 25 or not os.environ.get('GRAM_USE_GMP'):
        return det_integer(matrix) == target
    import ctypes
    entries = [str(x).encode() for row in matrix for x in row]
    data = (ctypes.c_char_p * len(entries))(*entries)
    return bool(native_determinant()(len(matrix), data, str(target).encode()))


@lru_cache(maxsize=16384)
def check_complement(columns, free, expected):
    # The omitted rows of the Mobius matrix form a triangular integer matrix U.
    # Column operations which invert U leave the minor unchanged. The resulting
    # matrix [I; A] has complementary integral basis [-A^t; I].
    n = len(columns)
    m = len(free)
    relations = [dict(row) for profile, row in free]
    for j in range(n):
        for k, coefficient in columns[j][1]:
            if k != j:
                assert k > j
                for row in relations:
                    if j in row:
                        row[k] = row.get(k, 0) - coefficient * row[j]
    profiles = [p for p, _ in columns] + [p for p, _ in free]
    width = max(map(len, profiles))
    profiles = [p + (0,) * (width - len(p)) for p in profiles]
    common = tuple(map(min, zip(*profiles)))
    # Multiply the expected rational determinant by the product of all weights
    # and remove one common polynomial from each row of the complementary minor.
    target = [sum(p[i] for p in profiles) + (expected[i] if i < len(expected) else 0)
              - m * common[i] for i in range(width)]
    if any(v < 0 for v in target) or any(expected[width:]):
        return False
    terms = defaultdict(list)
    for i, p in enumerate(profiles):
        if i < n:
            vec = [(j, row[i]) for j, row in enumerate(relations) if row.get(i)]
        else:
            vec = [(i-n, 1)]
        if vec:
            exponent = tuple(a-b for a, b in zip(p, common))
            terms[exponent].append(vec)
    forms = []
    row_degrees = [0] * m
    for exponent, vectors in terms.items():
        entries = defaultdict(int)
        for vec in vectors:
            for a, u in vec:
                for b, v in vec:
                    if a >= b:
                        entries[a,b] += u*v
        nonzero = [(a,b,c) for (a,b),c in entries.items() if c]
        for a,b,c in nonzero:
            row_degrees[a] = max(row_degrees[a],sum(exponent))
            row_degrees[b] = max(row_degrees[b],sum(exponent))
        forms.append((exponent,nonzero))
    degree_bound = max(sum(row_degrees), sum(target))
    for x in range(width+1, width+degree_bound+2):
        matrix = [[0]*(j+1) for j in range(m)]
        for exponent,entries in forms:
            value = prod((x-i)**e for i,e in enumerate(exponent) if e)
            for a,b,c in entries:
                matrix[a][b] += c*value
        if not matches_determinant(matrix, prod((x-i)**e for i,e in enumerate(target) if e)):
            return False
    return True
