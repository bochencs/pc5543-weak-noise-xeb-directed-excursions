"""Finite diagnostics for the conditional sign and change of law in Part A.
Uses the standard library, integer convolutions and exact fractions.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement

if not __debug__:
    raise RuntimeError("Enable assertions")


def conditional(numerators):
    d=len(numerators)
    n=sum(numerators)
    # F=s/n. The draw probability q(y) is numerator/n.
    scores=[d*x-n for x in numerators]
    C=Q(sum(x*x for x in scores),n*n*d)
    if C==0:
        return 0,0
    assert sum(scores)==0
    assert Q(sum(x*p for x,p in zip(scores,numerators)),n*n)==C
    centered=[Q(x,n)-C for x in scores]
    u_mom=[sum(Q(abs(x),n)**k for x in scores)/d for k in range(1,5)]
    q_mom=[sum(abs(x)**k*Q(p,n) for x,p in zip(centered,numerators)) for k in range(1,4)]
    u1,u2,u3,u4=u_mom
    q1,q2,q3=q_mom
    assert u2==C and C**3<=u1**2*u4 and u3**2<=u2*u4
    assert q1>=u1-2*C
    assert abs(q2-C)<=u3+C*C
    assert q3<=4*(u3+u4+C**3)
    if not q2:
        return 1,0
    A=Counter()
    for x,p in zip(centered,numerators):
        v=(x*n*n)
        assert v.denominator==1
        if p:
            A[int(v)]+=p
    S={0:1}
    for j in range(1,7):
        N=Counter()
        for x,c in S.items():
            for y,w in A.items():
                N[x+y]+=c*w
        assert sum(N.values())==n**j and sum(x*k for x,k in N.items())==0
        pos=Q(sum(v for x,v in N.items() if x>0),n**j)
        neg=Q(sum(v for x,v in N.items() if x<0),n**j)
        abs_sum=Q(sum(abs(x)*v for x,v in N.items()),n**(j+2))
        assert abs_sum**2>=j*q1**2/12
        assert min(pos,neg)*4*j*q2>=abs_sum**2
        S=N
    return 1,6


def main():
    m=0
    k=0
    for d in (2,4,8):
        for n in range(d,2*d+1):
            for v in combinations_with_replacement(range(n+1),d):
                if sum(v)!=n:
                    continue
                a,b=conditional(v)
                m+=a
                k+=b
    print("Moment checks on nonconstant rational laws",m)
    print("Sign and symmetrization checks on independent samples",k)
if __name__=="__main__":
    main()
