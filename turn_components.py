"""Complementary Gram minors in a prescribed cyclic sector, over Q(x)."""
from collections import Counter, defaultdict
from functools import lru_cache
import sys
from diamond import depth, finer, normalize, profile, rotations
from folds import decode, signature, stars, monomial, field_x


def refinements(word, mask):
    """Lift each step to an incident edge with the prescribed image."""
    k=len(word)
    roots=list(range(k))
    def root(i):
        while i!=roots[i]:i=roots[i]
        return i
    def merge(i,j):
        i,j=root(i%k),root(j%k)
        roots[max(i,j)]=min(i,j)
    if isinstance(mask,dict):
        for i,j in mask["pairs"]:
            merge(i,j)
    else:
        for i,flags in enumerate(mask):
            if flags&1:merge(i,i+1)
            if flags&2:merge(i,i+3);merge(i+1,i+2)
    same=[root(i) for i in range(k)]
    sequence=[];adj=[[]];image=[];distance=[0]
    def visit(i,v):
        if i==k:
            if v==0:yield tuple(sequence)
            return
        a=word[i]
        fixed=sequence[same[i]] if same[i]<i else None
        for e,u in adj[v]:
            if image[e]==a and (fixed is None or fixed==e) and distance[u]<k-i:
                sequence.append(e);yield from visit(i+1,u);sequence.pop()
        if fixed is None and distance[v]+2<=k-i:
            u=len(adj);e=len(image);adj.append([(e,v)]);adj[v].append((e,u))
            distance.append(distance[v]+1);image.append(a);sequence.append(e)
            yield from visit(i+1,u)
            sequence.pop();image.pop();distance.pop();adj[v].pop();adj.pop()
    yield from visit(0,0)


@lru_cache(None)
def compare(atomdata, expected):
    n=max(j for _,row in atomdata for j,c in row)+1
    matrix=[[field_x.zero for j in range(n)] for i in range(n)]
    for w,row in atomdata:
        term=1/monomial(w)
        for i,a in row:
            for j,b in row:matrix[i][j]+=a*b*term
    result=field_x.one
    for i,row in enumerate(matrix):
        pivot=row[i];result*=pivot
        for other in matrix[i+1:]:
            if other[i]:
                scale=other[i]/pivot
                for j in range(i+1,n):
                    if row[j]:other[j]-=scale*row[j]
    return result==monomial(expected)


def evaluate(words,mask, *, integer_check=False):
    omitted=set(words)
    atoms=defaultdict(list);profiles={};forbidden=defaultdict(set)
    owner={}
    for j,w in enumerate(words):
        support={}
        for v in sorted(refinements(w,mask),key=max):
            c=1 if v==w else -sum(a for u,a in support.items() if finer(v,u))
            if not c:continue
            support[v]=c;atoms[v].append((j,c))
            if v not in profiles:profiles[v]=profile(decode(v)[1])
            if max(v)==max(w)+1 and v not in omitted:
                m={a:b for a,b in zip(v,w)}; pairs=defaultdict(list)
                for a,b in m.items():pairs[b].append(a)
                (pair,)= [p for p in pairs.values() if len(p)==2]
                forbidden[v].add(tuple(sorted(pair)))
                owner[v]=j
    # Partition omitted columns by overlap of nonzero Mobius supports.
    parents=list(range(len(words)))
    def root(i):
        while i!=parents[i]:
            parents[i]=parents[parents[i]]
            i=parents[i]
        return i
    for row in atoms.values():
        for j,_ in row[1:]:
            parents[root(j)]=root(row[0][0])
    groups=defaultdict(list)
    for j in range(len(words)):
        groups[root(j)].append(j)
    atom_groups=defaultdict(list)
    for v,row in atoms.items():
        atom_groups[root(row[0][0])].append((v,row))
    changes=defaultdict(Counter)
    for v,lost in forbidden.items():
        shifts=changes[root(owner[v])]
        found=0
        for star in stars(decode(v)[1]):
            for j,f in enumerate(star):
                n=sum((e,f) in lost for e in star[:j])
                if n:shifts[j]-=1;shifts[j-n]+=1;found+=n
        assert found==len(lost)
    total=Counter()
    for key,indices in groups.items():
        target=changes[key].copy()
        total.update(target)
        numbering={j:i for i,j in enumerate(indices)}
        for j in indices:target.subtract(dict(enumerate(profiles[words[j]])))
        spec=tuple(sorted((profiles[v],tuple((numbering[j],n) for j,n in row))
                          for v,row in atom_groups[key]))
        exp=tuple(target[i] for i in range(max(target)+1))
        if integer_check:
            from integer_minor import check_complement
            ordered = sorted(indices, key=lambda j: -max(words[j]))
            position = {j:i for i,j in enumerate(ordered)}
            data = {v:(profiles[v],tuple(sorted((position[j],c) for j,c in row)))
                    for v,row in atom_groups[key]}
            columns = tuple(data.pop(words[j]) for j in ordered)
            valid = check_complement(columns,tuple(sorted(data.values())),exp)
        else:
            valid = compare(spec,exp)
        if not valid:
            raise ArithmeticError((words,mask,indices,target))
    return total


def run(path):
    groups=defaultdict(set)
    for line in open(path):
        w=normalize(line.strip());mask=signature(w);k=len(w)
        key=min(mask[h:]+mask[:h] for h in range(k))
        groups[key].update(v for h,v in enumerate(rotations(w)) if mask[h:]+mask[:h]==key)
    total=Counter();tally=0
    for key,ws in sorted(groups.items(),key=lambda g:-len(g[1])):
        orbit=len({key[h:]+key[:h] for h in range(k)})
        sh=evaluate(sorted(ws),key)
        total.update({i:orbit*n for i,n in sh.items()})
        tally+=orbit*len(ws)
    print('degree',k,'omitted',tally,'sector orbits',len(groups),'max',max(map(len,groups.values())),'exponents',sorted(total.items()),flush=True)
    return total
if __name__=='__main__':
    for p in sys.argv[1:]:run(p)
