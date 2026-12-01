from collections import Counter
import sys
from itertools import combinations
from functools import lru_cache

from diamond import depth, normalize, finer, rotations
from folds import decode, signature, stars
from turn_components import refinements


def merge(w,a,b):
    return normalize(tuple(a if e==b else e for e in w))


def folds(w):
    return {merge(w,a,b) for row in stars(decode(w)[1]) for a,b in combinations(row,2)}


@lru_cache(maxsize=16384)
def admitted(w,s):
    try:
        vs,ps=decode(w)
    except ValueError:
        return False
    return depth(vs,ps)<=s


def alternative(p,q,s):
    if max(p)>max(q):p,q=q,p
    if max(p)<max(q):
        return any(finer(w,p) and admitted(w,s) for w in folds(q))
    if any(admitted(w,s) for w in folds(p).intersection(folds(q))):return True
    meet=normalize(tuple(zip(p,q)))
    return max(meet)==max(p)+1 and admitted(meet,s)


def run(file,s):
    counts=Counter()
    for line in open(file):
        w=normalize(line.strip())
        fine=[v for v in refinements(w,signature(w)) if max(v)==max(w)+1 and admitted(v,s)]
        assert len(fine)<=2
        coarse=[v for v in folds(w) if admitted(v,s)]
        for p,q in combinations(coarse+fine,2):
            assert alternative(p,q,s),(w,p,q)
        counts[len(fine)]+=len(set(rotations(w)))
    print('Stage',s,'omissions with 0, 1, 2 retained single splits:',[counts[i] for i in range(3)],flush=True)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]))
