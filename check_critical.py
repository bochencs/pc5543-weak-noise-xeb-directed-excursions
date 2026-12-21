"""Independent finite cone and periodic transfer checks for Sections 2 and 3.

Use ordinary Python + NumPy. Exact checks use integer arithmetic and Fraction.
Last columns of the periodic experiment are diagnostics, not asymptotic proofs.
"""
import math
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

def transfer_row(mask):
    """Integer weights on the outgoing active-gate mask, denominator 5**bit_count."""
    v = {0: 1}
    for i in range(mask.bit_length()):
        if mask >> i & 1:
            w = defaultdict(int)
            for src, c in v.items():
                w[src | 1 << i] += c
                w[src | 2 << i] += c
                w[src | 3 << i] += 3*c
            v = dict(w)
    return v

def infinite_cone(depth=9):
    # Positive probabilities of active gates in the forward half-cone.
    v = {1: F(1)}
    # Independently iterate a pair of boundaries, killing their meeting.
    g = {1: F(1)}
    for t in range(1, depth+1):
        a = sum(p / 5**s.bit_count() for s,p in v.items())
        b = sum(F(2,5)*p for s,p in v.items() if s.bit_count()==1)
        aa = F(4,15)*sum(p*(1-F(1,4**i)) for i,p in g.items())
        bb = F(8,5)*sum(p*i/4**i for i,p in g.items())
        assert (a,b)==(aa,bb), (t,a,b,aa,bb)
        assert sum(v.values())==1
        print("cone",t,a,b)
        w = defaultdict(F)
        for s,p in v.items():
            for r,c in transfer_row(s).items():
                w[r] += p*c/5**s.bit_count()
        v = dict(w)
        w = defaultdict(F)
        for j,p in g.items():
            for i,c in [(j-1,4),(j,8),(j+1,4)]:
                if i>0:
                    w[i] += p*c/25
        g = dict(w)
    row=lambda l:F(25,4)*F(1,4)**l if l>0 else F(0)
    for j in range(1,64):
        assert (17*row(j)-4*row(j-1)-4*row(j+1))/25 == int(j==1)
    s1,s2,s3=F(1,3),F(1,15),F(16,225)
    at = F(4,15)*F(25,4)*(s1-s2)
    bt = F(8,5)*F(25,4)*s3
    assert (at,bt)==(F(4,9),F(32,45))
    assert F(3,2)*(F(1,3)+2*at)==F(11,6) and F(3,4)*bt==F(8,15)
    print("Green function sums",at,bt,"critical exponents",F(11,6),F(8,15))

def periodic_transfer(n,L,gamma):
    # Transfer from inputs to outputs, aggregating by active gates before a layer.
    # Carry is the previous gate's contribution to the next matching.
    m=n//2
    x=(1-gamma)**2
    a=np.zeros((2,2,2,2))
    for carry in (0,1):
        a[carry,0,carry,0]=1
        for left,right,weight in [(1,0,x/5),(0,1,x/5),(1,1,3*x*x/5)]:
            a[carry,1,carry|left,right]+=weight
    # axis order before: (initial carry, current carry, unprocessed inputs, produced outputs)
    # axis order after: (initial carry, final carry, produced outputs)
    a=a.transpose(3,2,0,1).reshape(4,4)
    count=np.array([i.bit_count() for i in range(1<<m)])
    v=np.power(3.,count)
    v[0]=0.
    for _ in range(1,L):
        y=np.eye(2)[:,:,None]*v[None,None,:]
        for j in range(m):
            # The next consumed bit is the highest remaining, output is appended at right.
            y=(y.reshape(2,4,-1).transpose(0,2,1)@a.T).reshape(
                2,-1,2,2).transpose(0,2,1,3).reshape(2,2,-1)
        v=y[0,0]+y[1,1]
        assert v[0]==0
    return v @ np.power((2*x+x*x)/15,count)

def brute_support(n,L,gamma):
    v={s: F(1) for s in range(1,2**n)}
    x=(1-gamma)**2
    for j in range(L):
        for i in range(j%2,n,2):
            left,right=1<<i,1<<((i+1)%n)
            w=defaultdict(F)
            for s,p in v.items():
                if s&(left|right):
                    s &= ~(left|right)
                    w[s|left]+=p*x/5
                    w[s|right]+=p*x/5
                    w[s|left|right]+=3*p*x*x/5
                else:
                    w[s]+=p
            v=dict(w)
    return sum(p/3**s.bit_count() for s,p in v.items())

def check_periodic():
    cases=0
    for n in [2,4,6,8]:
        for L in [1,2,3,5]:
            for gamma in [F(0), F(1,2*n), F(1,7), F(1)]:
                direct=float(brute_support(n,L,gamma))
                fast=periodic_transfer(n,L,float(gamma))
                assert abs(direct-fast)<2e-12*max(1.,abs(direct)),(n,L,gamma,direct,fast)
                cases+=1
    print("positive periodic transfer vs exact full support",cases)
    # Illustrative finite lengths, not a proof of an admissible c or alpha.
    c=5
    for alpha in [0.1,0.25]:
        target=11*alpha/6+8*c*alpha**2/15
        print("alpha",alpha,"c",c,"predicted limit log(m/w)",target)
        for n in [6,8,10,12,14,16,18,20]:
            L=n*c
            gamma=alpha/n
            m=periodic_transfer(n,L,gamma)
            logw=n*L*math.log1p(-.75*(2*gamma-gamma**2))
            obs=math.log(m)-logw
            print(f"n={n:2d} log(m/w)={obs:.9f} gap={obs-target:+.9f}")

def haar(rng,d):
    z=rng.standard_normal((d,d))+1j*rng.standard_normal((d,d))
    q,r=np.linalg.qr(z)
    return q*(r.diagonal()/abs(r.diagonal()))

def check_idle():
    rng=np.random.default_rng(5543)
    cases=0
    for empty in [False,True]:
        for K in range(5):
            d=8
            E=[]
            for j in range(K):
                X=np.array([[0,1],[1,0]])
                Z=np.diag([1,-1])
                E.append(np.kron(np.kron(X if j%2==0 else Z,Z),X))
            A=[haar(rng,d) for _ in range(K+1)]
            if empty: A[-1]=np.eye(d)
            def run(S):
                v=np.zeros((d,d),dtype=complex)
                v[0,0]=1
                for j,U in enumerate(A):
                    v=U@v@U.conj().T
                    p=np.trace(v)/d*np.eye(d)
                    if S is not None:
                        v=p if j in S else v-p
                    if j<K:
                        v=E[j]@v
                return d*v.diagonal()
            all_terms={s:run(s) for s in
                     [frozenset(i for i in range(K+1) if m>>i&1) for m in range(1<<(K+1))]}
            assert np.allclose(run(None),sum(all_terms.values()),atol=1e-12,rtol=0.)
            for j in range(K+1):
                prefix=np.eye(d,dtype=complex)
                other=prefix.copy()
                for k in range(j):
                    prefix=A[k]@prefix
                    other=E[k]@A[k]@other
                a=prefix[:,0].conj()@other[:,0]
                suffix=np.eye(d,dtype=complex)
                other=suffix.copy()
                for k in range(j,K):
                    suffix=A[k+1]@suffix
                    other=A[k+1]@E[k]@other
                b=(other@suffix.conj().T).diagonal()
                z=sum(t for s,t in all_terms.items() if j in s)
                assert np.allclose(z,a*b,atol=1e-12,rtol=0.)
                cases+=1
    print("cross matrix and per-cut idle amplitude identities",cases)
    v=[30,-12,1]
    margin=sum(x*y*(math.factorial(i+j+1)-math.factorial(i+j+2))
               for i,x in enumerate(v) for j,y in enumerate(v))
    assert margin==12
    print("low-output polynomial margin",margin)

if __name__=="__main__":
    infinite_cone()
    check_idle()
    check_periodic()
