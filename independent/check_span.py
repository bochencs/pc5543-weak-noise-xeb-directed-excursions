"""Enumerate all output occupancies for span <=4 and test both span laws."""
from fractions import Fraction as Q
from itertools import product
from decimal import Decimal, getcontext

getcontext().prec = 65
rows = [(0, 800, [0]), (800, 860, [100,0]), (860, 910, [100,0]),
        (910, 930, [190,75,40,0]), (930, 950, [190,75,40,0]),
        (950, 970, [190,75,40,0]), (970, 979, [240,105,55,0]),
        (979, 987, [240,105,55,0]), (987, 994, [240,105,55,0]),
        (994, 1000, [240,105,55,0])]
base = Decimal('0.114')


def gain(left,right):
    assert left >= right >= 0
    if right == 0:
        return base*left
    return max(base*left+(1-base)*right,
               (((11*right.ln()+14*((5*left+9*right)/14).ln())/25).exp()))


for lower,upper,weights in rows:
    t = Decimal(lower)/1000
    ratios = [Decimal(w)/1000 for w in weights]
    h = [Decimal(1)]
    for r in ratios:
        h.append(h[-1]*r)
    growth = [2*base+(1-2*base)*t*h[1]]
    for j in range(2,len(h)):
        gains = [h[j-2+i]*t**(2*j-3+i)/h[j-1] for i in range(3)]
        growth.append(gain(gain(*gains[:2]),gain(*gains[1:])))
    t = Decimal(upper)/1000
    limit = max((2*t/5+3*t*t/20)**2,(2*t/5+(t+3*t*t)/10)**4)/t
    assert min(growth)-limit > Decimal('0.001')
    print(lower,upper,"gap",round(min(growth)-limit,9))

count = 0
for j in range(1,5):
    for inside in product([0,1],repeat=max(0,j-2)):
        active = [0]+[i for i,a in enumerate(inside,1) if a]
        if j>1:
            active.append(j-1)
        for t in [Q(1,7), Q(3,4), Q(97,100), Q(1)]:
            total = 0
            for out in product([1,2,3], repeat=len(active)):
                occupied = [2*x+i for x,q in zip(active,out) for i in [0,1] if q & (1<<i)]
                span = (max(occupied)+1)//2 - (min(occupied)+1)//2 + 1
                marks = int(out[0] == 2) + int(out[-1] == 1)
                assert span == (2-marks if j==1 else j+1-marks)
                assert len(occupied) - 1 <= (1-marks if j==1 else 2*j-1-marks)
                prob = t**len(occupied) * Q(3**out.count(3),5**len(active))
                total += prob*Q(4)**(j-span)
                count += 1
            expected = (t*(8+3*t)/20 if j==1 else
                        t*t*(5+3*t)**2/100*((2*t+3*t*t)/5)**sum(inside))
            assert total == expected
print("All",count,"occupancy cases passed.")
