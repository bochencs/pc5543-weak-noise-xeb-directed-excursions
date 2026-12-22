"""Exact arithmetic certificate for LOCALIZATION. Standard library only."""
from fractions import Fraction as Q
from math import factorial

if not __debug__:
    raise RuntimeError("Use assertions")
base=Q(114,1000)
x=Q(13,6)
assert sum((-x)**i/factorial(i) for i in range(14))>base

def floor_root(power,degree):
    # Largest integer k satisfying (k / 10^7)^degree <= power.
    scale=10**7
    lo,hi=0,scale+1
    while hi-lo>1:
        m=(lo+hi)//2
        if m**degree*power.denominator<=power.numerator*scale**degree:
            lo=m
        else:
            hi=m
    assert Q(lo,scale)**degree<=power<Q(hi,scale)**degree
    return Q(lo,scale)

def G(A,B):
    assert 0<=B<=A<=1
    return max(base*A+(1-base)*B,floor_root(B**11*((5*A+9*B)/14)**14,25))

def lower(t,ratios):
    low=[2*base+(1-2*base)*t*ratios[0]]
    for j,(x,y) in enumerate(zip(ratios,ratios[1:]),2):
        low.append(t**(2*j-3)*G(G(Q(1),t*x), t*x*G(Q(1),t*y))/x)
    return min(low)

def upper(t):
    return t*max((8+3*t)/20,t*(5+3*t)**2/100)**2

def check():
    rows=[
        (0,800,[0]),(800,860,[100,0]),(860,910,[100,0]),
        (910,930,[190,75,40,0]),(930,950,[190,75,40,0]),
        (950,970,[190,75,40,0]),(970,979,[240,105,55,0]),
        (979,987,[240,105,55,0]),(987,994,[240,105,55,0]),
        (994,1000,[240,105,55,0])]
    end=0
    for l,h,x in rows:
        assert l==end
        end=h
        v=lower(Q(l,1000),[Q(y,1000) for y in x])
        w=upper(Q(h,1000))
        print(l,h,x,int(v*10**6),-int((-w*10**6)//1),int((v-w)*10**6))
        assert v-w>Q(1,1000)
    assert end==1000

if __name__=="__main__":
    check()
