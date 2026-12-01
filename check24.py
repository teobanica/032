"""Verify every star sector in degree 24, using the gram-22 code."""
import argparse
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path
from star_sectors import signature
from diamond import normalize
from turn_components import evaluate


def sectors(path):
    groups = defaultdict(set)
    with path.open('rb') as stream:
        for line in stream:
            word = bytes(normalize(line.rstrip(b'\n')))
            tests = signature(word)
            rotations = [tests[i:] + tests[:i] for i in range(len(word))]
            canonical = min(rotations)
            for i, rotated in enumerate(rotations):
                if rotated == canonical:
                    groups[canonical].add(bytes(normalize(word[i:] + word[:i])))
    return groups


def check_sector(item):
    tests, words = item
    k = len(tests)
    multiplicity = len({tests[i:] + tests[:i] for i in range(k)})
    equalities = [(i, (i+j) % k) for i, mask in enumerate(tests)
                  for j in range(1, k) if mask & (1 << j)]
    correction = evaluate(sorted(map(tuple, words)), {'pairs': equalities},
                          integer_check=True)
    return multiplicity * len(words), {i: multiplicity*v for i,v in correction.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('words', type=Path)
    parser.add_argument('--jobs', type=int, default=4)
    args = parser.parse_args()
    groups = sectors(args.words)
    print('Star sectors up to rotation:', len(groups), flush=True)
    print('Largest omitted block:', max(map(len,groups.values())), flush=True)
    exponents = Counter()
    count = 0
    with Pool(args.jobs) as pool:
        for i, (n, delta) in enumerate(pool.imap_unordered(
                check_sector, sorted(groups.items(), key=lambda p:-len(p[1])), chunksize=4), 1):
            count += n
            exponents.update(delta)
            if i % 20000 == 0:
                print('Sectors verified:', i, flush=True)
    print('Omitted diagrams:', count)
    print('Exponents:', sorted(exponents.items()), flush=True)


if __name__ == '__main__':
    main()
