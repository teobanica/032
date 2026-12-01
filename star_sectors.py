"""Exact square-commuting corrections using all cyclic star-interval tests."""
from collections import Counter, defaultdict
from pathlib import Path
import sys
from diamond import normalize
from folds import decode
from turn_components import evaluate


def signature(word):
    k=len(word)
    _,parents=decode(word)
    endpoint=[(1<<(e+1)) | (1<<p) for e,p in enumerate(parents[1:])]
    result=[]
    for i,first in enumerate(word):
        center=endpoint[first]
        mask=0
        for offset in range(1,k):
            edge=word[(i+offset)%k]
            center &= endpoint[edge]
            if not center:break
            if edge==first:mask |= 1<<offset
        result.append(mask)
    return tuple(result)


def compare_file(path):
    groups=defaultdict(set)
    for line in Path(path).read_bytes().splitlines():
        word=normalize(line)
        sig=signature(word)
        k=len(word)
        keys=[sig[i:]+sig[:i] for i in range(k)]
        key=min(keys)
        for i,m in enumerate(keys):
            if m==key:
                groups[key].add(normalize(word[i:]+word[:i]))
    print('degree',k,'star-sector orbits',len(groups),'largest omitted block',
          max(map(len,groups.values())),flush=True)
    total=Counter()
    n=0
    for sig,words in sorted(groups.items(),key=lambda z:-len(z[1])):
        orbit=len({sig[i:]+sig[:i] for i in range(k)})
        n+=orbit*len(words)
        pairs=[(i,(i+j)%k) for i,mask in enumerate(sig) for j in range(1,k) if mask>>j&1]
        delta=evaluate(sorted(words),{'pairs':pairs},integer_check=True)
        total.update({i:m*orbit for i,m in delta.items()})
    print('omitted',n,'correction exponents',dict(sorted(total.items())),flush=True)
    return total

if __name__=='__main__':compare_file(sys.argv[1])
