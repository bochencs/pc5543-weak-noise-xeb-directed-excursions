"""Exact small-size checks of PRESSURE, SUBCRITICAL and FIXED.

The additive Pauli calculation includes identity and acts on axis-resolved
strings. It is compared with multiplicative noise on Pauli supports and a
third calculation on partial swaps. No asymptotic conclusion is inferred.
"""
from fractions import Fraction as F
from collections import defaultdict
from functools import cache
from itertools import product

if not __debug__:
    raise RuntimeError("Use assertions")

@cache
def pairs(n, j):
    return tuple((1 << i, 1 << ((i+1) % n)) for i in range(j%2, n, 2))

def step(v, kernel):
    w = defaultdict(F)
    for s,p in v.items():
        if p:
            for t,coef in kernel(s):
                w[t] += p*coef
    return dict(w)

def support_gate(v, a, b, tilt=F(0)):
    def row(s):
        s0=s & ~(a|b)
        if s0==s:
            yield s,1
        else:
            # tilt is e V in the notation of FIXED.
            w=F(2,5)+tilt*(F(2,3) if s & a and s & b else -1)
            yield s0 | a,w/2
            yield s0 | b,w/2
            yield s0 | a | b,1-w
    return step(v, row)

def multiply(v, n, j, t, marks):
    def factor(s, i):
        if (j,i) in marks:
            return F(-1,3) if s >> i & 1 else 1
        return t if s >> i & 1 else 1
    # Used only when all axes are known uniform at this slice.
    return {s:p*prod_f(factor(s,i) for i in range(n)) for s,p in v.items()}

def prod_f(gen):
    x=F(1)
    for y in gen:
        x*=y
    return x

def twirl(v,n,j):
    for a,b in pairs(n,j):
        v=support_gate(v,a,b)
    return v

def swap(n,L,t):
    d=1<<n
    v={0:F(1)}
    for a,b in pairs(n,0):
        v=step(v, lambda s: ((s,F(4,5)),(s|a|b,F(4,5))))
    for j in range(L):
        if j:
            for a,b in pairs(n,j):
                def row(s):
                    if bool(s&a)==bool(s&b):
                        yield s,1
                    else:
                        yield s&~(a|b),F(2,5)
                        yield s|a|b,F(2,5)
                v=step(v,row)
        assert max(v.values())<=1
        old=v
        for a in range(n):
            x=1<<a
            v=step(v,lambda s: ((s,t),(s^x,(1-t)/2)) if s&x else ((s,1),))
        h=lambda s:F(1<<s.bit_count(), d)
        h_new=sum(p*h(s) for s,p in v.items())
        h_old=sum(p*h(s)*((1+3*t)/4)**s.bit_count() for s,p in old.items())
        assert h_new==h_old
        assert sum(p/F(1<<s.bit_count()) for s,p in v.items())==1
    return sum(v.values())-1

@cache
def groups(n,j):
    blocks=defaultdict(list)
    for P in range(1<<(2*n)):
        S=P|(P>>n)
        blocks[tuple(bool(S&(a|b)) for a,b in pairs(n,j))].append(P)
    return tuple(tuple(g) for g in blocks.values())

def additive(n,L,t,cuts,marks):
    d=1<<n
    v={P:F(1) for P in range(0,d*d,d)}
    for j in range(L):
        w={}
        for g in groups(n,j):
            p=sum((v.get(P,F(0)) for P in g),F(0))/len(g)
            if p:
                w.update({P:p for P in g})
        v={0:w.get(0,F(0))} if j in cuts else w
        for i in range(n):
            X,Z=1<<i,1<<(n+i)
            if (j,i) in marks:
                # A fixed X axis, diagonal input and output use only Z.
                v={P^X:p for P,p in v.items()}
            else:
                v=step(v,lambda P: ((P,(1+3*t)/4),(P^X,(1-t)/4),
                                      (P^Z,(1-t)/4),(P^X^Z,(1-t)/4)))
    return sum(v.get(P,F(0)) for P in range(0,d*d,d))

def segmented(n,L,t,cuts,marks):
    # Independent dual Fourier evaluation. A mark at the terminal slot
    # acts on Z (not an axis average) when propagated backwards.
    d=1<<n
    v={s:F(1) for s in range(d)}
    ans=F(1)
    for j in range(L):
        v=twirl(v,n,j)
        if j in cuts:
            ans *= sum(v.values())/d if j==min(cuts) else sum(v.values())/(d*d)
            if j==max(cuts):
                break
            v={s:F(3**s.bit_count()) for s in range(d)}
        v=multiply(v,n,j,t,marks)
    if not cuts:
        return sum(p/3**s.bit_count() for s,p in v.items())
    v={s:F(1) for s in range(d)}
    for j in range(L-1,max(cuts)-1,-1):
        if j==L-1:
            v={s:p*prod_f((-1 if (j,i) in marks else t)
                          for i in range(n) if s>>i&1) for s,p in v.items()}
        else:
            v=multiply(v,n,j,t,marks)
        if j!=max(cuts):
            v=twirl(v,n,j)
    return ans*sum(v.values())/d

def check_cuts():
    count=0
    for n,L in [(2,3),(4,1),(4,2),(4,4)]:
        for t in [F(0),F(1,2),F(9,10),F(1)]:
            ref=swap(n,L,t)
            for cutmask in range(1<<L):
                cuts={j for j in range(L) if cutmask>>j&1}
                norm=segmented(n,L,t,cuts,set())
                assert cuts or norm==1+ref
                for marks in [set(),{(0,0)}, {(j,j%n) for j in range(L)}]:
                    if not cuts and marks:
                        continue
                    actual=additive(n,L,t,cuts,marks)
                    expected=segmented(n,L,t,cuts,marks)
                    assert actual==expected, (n,L,t,cuts,marks,actual,expected)
                    # Forcing a relative label can only decrease the dual
                    # overlap relative to removing the noise at marked sites.
                    assert actual>=0
                    assert actual*((1+3*t)/4)**len(marks)<=norm
                    count+=1
    print("additive/damped Fourier cut identities and forced marks",count)

def check_tilt():
    comparisons=0
    for n in (4,6):
        for t in [F(1,4),F(3,4),F(9,10)]:
            for e in [F(0),F(1,200),F(1,100)]:
                p1,p2=F(2,5)-e,F(2,5)+F(2,3)*e
                rho=t*max(p2/p1,(1-p1)/(1-p2))
                assert rho<1
                kappa=(1-rho)**2/(1+3*rho/2)
                v={1<<i:F(1,n) for i in range(n)}
                der={}
                for j in range(10):
                    for a,b in pairs(n,j):
                        base=support_gate(v,a,b,e)
                        shifted=support_gate(v,a,b,e+1)
                        der=support_gate(der,a,b,e)
                        der={s:der.get(s,0)+shifted.get(s,0)-base.get(s,0)
                             for s in der.keys()|base.keys()|shifted.keys()}
                        v=base
                    v=multiply(v,n,j,t,set())
                    der=multiply(der,n,j,t,set())
                    assert sum(der.values())<=-kappa*(j+1)*sum(v.values())
                    for s in v:
                        for i in range(n):
                            if s>>i&1:
                                continue
                            # Total support mass to individual-axis mass.
                            assert v.get(s|(1<<i),0)<=3*rho*v[s]
                            comparisons+=1
    print("tilted transitions, derivatives and monotone axis comparisons",comparisons)

if __name__=="__main__":
    check_tilt()
    check_cuts()
