"""Independent consistency checks for the Airy projection and normalizations."""
from decimal import Decimal as D, getcontext, ROUND_CEILING
from fractions import Fraction as F
from itertools import product
from math import sqrt

if not __debug__:
    raise RuntimeError("Use assertions")
getcontext().prec = 90
r = D(16)/25
alpha = -2*r.ln()/3
size = 480
R = D(10)

def shoot(value):
    # y(x)=sum a_j (x/R)^j solves y(0)=0,y'(0)=1.
    a = [D(0),R]
    c = -4*value*R**2
    d = 12*alpha*R**3
    for j in range(size-2):
        a.append((c*a[j]+(d*a[j-1] if j else 0))/((j+2)*(j+1)))
    return a

def integrals():
    lo, hi = D("1.3"), D("1.4")
    assert sum(shoot(lo))>0>sum(shoot(hi))
    for _ in range(200):
        x = (lo+hi)/2
        if sum(shoot(x))>0:
            lo=x
        else:
            hi=x
    a=shoot(x)
    assert abs(sum(a))<D("1e-37")
    derivative=sum(c*j for j,c in enumerate(a))/R
    assert abs(derivative)<D("1e-11")
    i1=R*sum(c/(j+1) for j,c in enumerate(a))
    i2=R*sum(c*d/(j+k+1) for j,c in enumerate(a)
                         for k,d in enumerate(a))
    assert abs(i2-(1-derivative**2)/(12*alpha))<D("1e-32")
    print("Shooting on [0,10] with initial slope one")
    print("Lambda, integral, integral of square, ratio")
    print(*[format(z,".14f") for z in (x,i1,i2,i1*i1/i2)])
    return x,i1*i1/i2

def discrete(Lambda,I):
    # Independent finite differences at fixed R and inverse iteration.
    from math import exp
    for M in (20,40,80,160):
        N=10*M
        off=M**2/4
        diag=[2*off+float(3*alpha)*j/M for j in range(1,N)]
        pivot=diag[:]
        for i in range(1,N-1):
            pivot[i]-=off**2/pivot[i-1]
        v=[1.]*(N-1)
        for _ in range(50):
            for i in range(1,N-1):
                v[i]+=off*v[i-1]/pivot[i-1]
            v[-1]/=pivot[-1]
            for i in reversed(range(N-2)):
                v[i]=(v[i]+off*v[i+1])/pivot[i]
            eig=1/sqrt(sum(x*x for x in v)/M)
            v=[x*eig for x in v]
        overlap=(sum(v)/M)**2
        print("differences", M, "Lambda", eig, "ratio", overlap)
        assert abs(eig-float(Lambda))<1/M**2
        assert abs(overlap-float(I))<3/M**2

def calibration(Lambda,I):
    c=D(29)/7
    C=9/(50*r)*(5*c*alpha/2).exp()*I
    logR=C.ln()+3*c*alpha**2/8
    print("Illustrative c=29/7, C*, R limit",float(C),float(logR.exp()))
    for M in (10,100,1000,10**4,10**5):
        n=D(M)**3
        L=(c*n).to_integral_value(rounding=ROUND_CEILING)
        a=alpha+2*Lambda/(3*M**2)-8*n.ln()/(9*c*n)
        k0=(1+3*(1-a/n)**2)/4
        expr=C.ln()+(n*M).ln()+L*r.ln()-c*Lambda*M-n*L*k0.ln()
        assert abs(expr-logR)<D(10)/M**2
        print("M",M,"normalized difference",float(expr-logR))

def moments():
    # Joint stopped harmonic identity with the adjacent-gap middle wall shared.
    r=F(16,25)
    def H(d,h):
        return F(1,4**d)+F(1,4**h)-F(1,4**(d+h))
    for d,h in product(range(1,31),repeat=2):
        assert H(d,0)==H(0,h)==1
        total=sum(H(d+v-u,h+w-v) for u,v,w in product(range(2),repeat=3))
        assert r*total/8==H(d,h)
    for l in range(2,80):
        delta=sum((H(i-1+b,1)-F(1,4)) for i in range(1,l)
                                              for b in range(2))
        assert delta==F(5,4)*(1-F(1,4**(l-1)))
        correction=-F(3,4)-F(8,5)*(l-1)+F(2,5)*(F(l-1,4)+F(5,4))
        assert correction==F(5,4)-F(3,2)*l
    print("900 shared-wall harmonic equations, 78 endpoint sums")

if __name__=="__main__":
    moments()
    Lambda,I=integrals()
    discrete(Lambda,I)
    calibration(Lambda,I)
