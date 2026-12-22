"""Finite consistency checks of AIRY. No numerical estimate proves the limit."""
from collections import defaultdict
from fractions import Fraction as F
from math import log, sqrt, exp

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

r = F(16,25)

def transfer_checked(q=40):
    # Count paths of a one-pair deletion directly by four physical boundaries.
    # Coordinates are consecutive wall locations, separated in site units.
    states = {(-4*q,0,2,4*q+2): F(1)}
    hits = F(0)
    p = {1:F(1)}
    checks=0
    # For speed, full four-wall enumeration need only use the first steps.
    for j in range(1,q+1):
        nxt=defaultdict(F)
        for h,w in p.items():
            for a in (-1,1):
                for b in (-1,1):
                    nxt[h+(b-a)//2]+=w*F(4,25)
        step=nxt.pop(0,F(0))
        hits+=step
        p=dict(nxt)
        assert hits+sum(w*F(1,4**h) for h,w in p.items())==F(1,4)
        if j<=5:
            actual=defaultdict(F)
            repaired=F(0)
            for (a,b,c,d),v in states.items():
                for bits in range(16):
                    A,B,C,D=[x+(1 if bits>>i&1 else -1)
                             for i,x in enumerate((a,b,c,d))]
                    w=v*F(2,5)**4/r
                    if B==C:
                        repaired+=w
                    else:
                        actual[A,B,C,D]+=w
            assert repaired==step
            reduced=defaultdict(F)
            for (a,b,c,d),v in actual.items():
                reduced[(c-b)//2]+=v
            assert dict(reduced)==p
            checks+=len(actual)
            states=actual
    assert hits<F(1,4) and F(1,4)-hits<=r**q
    print("four-wall endpoint states",checks,"discounted repair",float(hits))

def row_coefficients():
    # For a fixed originally full pair enumerate retained individual sites.
    for i in range(101):
        u=F(i,100)
        t=1-u
        A=B=F(0)
        for a in range(2):
            for b in range(2):
                w=t**(a+b)*(u/2)**(2-a-b)
                if a==b==1:
                    A+=w
                elif a==b==0:
                    B+=w
                else:
                    A+=w*F(2,5)
                    B+=w*F(2,5)
        assert A==1-F(8,5)*u+F(3,5)*u*u
        assert B==F(2,5)*u-F(3,20)*u*u
        assert A+B/4==((1+3*t)/4)**2
    print("101 exact full-row identities A+B/4=k_0^2")

def eig(M, R, right, alpha):
    # Sturm count via positivity of scalar pivots, symmetric matrix for
    # diag(v_l) P. At l=N the upper approximation reflects the lost step.
    N=M*R
    size=N-1 if right=="Dirichlet" else N
    t=(1-alpha/M**3)**2
    k=(1+3*t)/4
    v=[k**(2*j) for j in range(size+1)]
    def positive(z):
        last=1
        for j in range(1,size+1):
            a=(.75 if j==N else .5)*v[j]
            last=z-a-(0 if j==1 else v[j-1]*v[j]/(16*last))
            if last<=0:
                return False
        return True
    lo,hi=0,1
    for _ in range(54):
        mid=(lo+hi)/2
        if positive(mid):
            hi=mid
        else:
            lo=mid
    return M**2*(1-(lo+hi)/2)

def spectrum():
    alpha=2/3*log(25/16)
    # Independent Airy value from the standard leading zero.
    airy=2.338107410459767*(9*alpha**2/4)**(1/3)
    print("n^(2/3) displacement predicted",2*airy/3,"Lambda",airy)
    for M in (10,20,40,80,160,320):
        lo=eig(M,4,"Neumann",alpha)
        hi=eig(M,4,"Dirichlet",alpha)
        assert lo<hi
        print("M",M,"R=4 eigenvalue corrections",lo,hi)
    assert abs(lo-airy)<0.0001 and abs(hi-airy)<0.0001

if __name__=="__main__":
    transfer_checked()
    row_coefficients()
    spectrum()
