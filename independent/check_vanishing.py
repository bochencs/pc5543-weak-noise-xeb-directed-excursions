"""Finite exact checks of the endpoint histories and initial damping bound."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product


def outcomes(sites, layer, size=None):
    starts = sorted({i - ((i-layer) % 2) for i in sites})
    if size is not None:
        starts = sorted({i % size for i in starts})
    for choices in product((1,2,3),repeat=len(starts)):
        nxt = tuple(sorted((i+j if size is None else (i+j)%size)
                           for i,choice in zip(starts,choices)
                           for j in (0,1) if choice & (1<<j)))
        yield nxt, 3**choices.count(3), len(starts)


history = {((),(0,)):1}
for layer in range(5):
    updated = defaultdict(int)
    for (past,sites),mass in history.items():
        for nxt,weight,active in outcomes(sites,layer):
            past_now = past+((nxt[0],nxt[-1]),)
            updated[past_now,nxt] += mass*weight*5**(layer+1-active)
    history = updated
    totals = defaultdict(int)
    for (past,sites),mass in history.items():
        totals[past] += mass
    assert sum(totals.values()) == 5**((layer+1)*(layer+2)//2)
    for (past,sites),mass in history.items():
        width = max(0,sites[-1]-sites[0]-1)
        assert mass*4**width == totals[past]*3**max(0,len(sites)-2)
    print("layer",layer+1,"endpoint histories",len(totals),"histories with support",len(history))

cases = 0
for size in (4,6,8):
    for t in (Q(1,7),Q(4,5),Q(9999,10000)):
        coeff = {s: Q(1) for k in range(size+1) for s in combinations(range(size),k)}
        for layer in range(4):
            updated = defaultdict(Q)
            for sites,mass in coeff.items():
                for nxt,weight,active in outcomes(sites,layer,size):
                    updated[nxt] += mass*Q(weight,5**active)*t**len(nxt)
            coeff = updated
            assert sum(coeff.values()) <= (1+t**(layer+1))**size
            cases += 1
print("Initial damping checks passed:", cases)
