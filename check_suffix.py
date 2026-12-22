"""Finite exact checks for MODERATE Sections 2 and 5 and CLT-SUFFIX.
No external packages. These checks concern identities and inequalities only.
"""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product

if not __debug__:
    raise RuntimeError("Use assertions")

# V stores twice the real-valued length, with b a half-integer.
def distances(n, s):
    points=[i for i in range(n) if (s >> i) & 1]
    assert points
    return tuple(y-x for x,y in zip(points,points[1:]+[points[0]+n]))

def weights(n, gap, b):
    return sum(min(2*g,b) for g in gap)

def match(n,par):
    return [1<<i | 1<<((i+1)%n) for i in range(par,n,2)]

def cover_test(n):
    lm=(1<<n)-1
    gens=[]
    for a in range(1,1<<n):
        shifted=((a<<1) | (a>>(n-1))) & lm
        q=(a&~shifted).bit_count()
        gens.append((a,q))
    count=0
    for s in range(1,1<<n):
        d=distances(n,s)
        covers=[(a.bit_count(),q) for a,q in gens if not (s&~a)]
        for b in range(2,2*n+2):
            assert weights(n,d,b)==min(2*l+(b-2)*q for l,q in covers)
            count+=1
    return count

def transfer_test(n):
    gap={s:distances(n,s) for s in range(1,1<<n)}
    count=0
    for par in range(2):
        pairs=match(n,par)
        groups=defaultdict(list)
        for s,d in gap.items():
            groups[tuple(bool(s&p) for p in pairs)].append(d)
        for b in range(2,2*n+2):
            for vals in groups.values():
                low=min(weights(n,g,b+4) for g in vals)
                high=max(weights(n,g,b) for g in vals)
                assert high<=low
                count+=len(vals)**2
    return count

def swap_test(n,R):
    pairs=match(n,0)
    # Unnormalized integer weights in units 1/5 per active pair update.
    start={sum(b*m for b,m in zip(bits,pairs)):
           4**sum(bits) for bits in product(range(2),repeat=n//2)}
    p=start
    den=5**(n//2)
    vals=[]
    lm=(1<<n)-1
    for t in range(1,R+1):
        if t>1:
            for m in match(n,(t-1)%2):
                q=defaultdict(int)
                for s,x in p.items():
                    if s&m in (0,m):
                        q[s]+=5*x
                    else:
                        q[s&~m]+=x
                        q[s|m]+=4*x
                p=q
                den*=5
        one=[sum(x for s,x in p.items() if s>>j&1) for j in range(n)]
        assert max(one)==min(one)
        assert sum(p.values())==den
        assert p[lm]*den**(n-1)>=one[0]**n
        vals.append(F(one[0],den))
    return vals

def inversion(k):
    # Signed amplitudes with prescribed cuts and exact exposed projections.
    # Each zeta coefficient is the amplitude after forcing specified idle cuts.
    ans=0
    full=(1<<k)-1
    a={s:13*s*s-53*s+212 + (113-7*s*s)*10**10 for s in range(1<<k)}
    zeta={s:sum(x for e,x in a.items() if s&e==s) for s in a}
    for s,x in a.items():
        rest=full^s
        v=rest
        w=0
        while True:
            w+=(-1)**v.bit_count()*zeta[s|v]
            if not v:
                break
            v=(v-1)&rest
        assert w==x
        ans+=1
    return ans

def law(gamma, axis):
    pp=[1-3*gamma/4]+[gamma/4]*3
    p=[x*pp[j^axis] for j,x in enumerate(pp)]
    return [x/sum(p) for x in p]

if __name__=="__main__":
    print("Exact covers",sum(cover_test(n) for n in (2,4,6,8,10)))
    print("All matched transitions",sum(transfer_test(n) for n in range(2,13,2)))
    vals={n:swap_test(n,9) for n in range(4,15,2)}
    for n,v in vals.items():
        for t,z in enumerate(v,1):
            if 2*t+2<n:
                assert z==vals[14][t-1]
    print("All-swap tests",sum(map(len,vals.values())))
    print("Exposed inversions",sum(inversion(k) for k in range(10)))
    total=0
    for n in range(4,154,2):
        for axis in range(4):
            orig=law(F(1,6*n),axis)
            high=law(F(1,2*n),axis)
            assert all(x<=(1+F(1,n))*y for x,y in zip(orig,high))
            total+=len(orig)
    print("Conditional first-path probabilities",total)
    total=0
    for j in range(2,40):
        for i in range(1,j):
            p=F(i,j)
            for k in range(0,41):
                x=F(k,40)
                lhs=x*x/(2*p)+(1-x)**2/(2*(1-p))
                assert lhs==F(1,2)+(x-p)**2/(2*p*(1-p))
                total+=1
    print("Shot/circuit allocations",total)
