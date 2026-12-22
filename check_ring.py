"""Integer tests for Appendix D. No external dependencies."""
from math import comb
from itertools import product

if not __debug__:
    raise RuntimeError("Use assertions")

# Killed lazy walk x4 per step. Compare the entire nonnegative half line.
walk={0:1}
count=0
for length in range(130):
    for x in range(length+1):
        reflected=comb(2*length,length+x)-comb(2*length,length+x+2)
        assert walk[x]==reflected
        count+=1
    walk={x:walk.get(x-1,0)+2*walk.get(x,0)+walk.get(x+1,0)
          for x in range(length+2)}

# Lift each short arc and every possible pair of endpoints in its cone.
lifted=0
for n in (144,222,398):
    R=(n-101)//20
    for start in range(0,n,2):
        H=n//8
        for left in range(start-H,start+R+H):
            for offset in range(min(R,start+R+H-left)):
                right=left+offset
                assert left % n!=right % n or left==right
                for parity in range(2):
                    span=(right-parity)//2-(left-parity)//2+1
                    assert 1<=span<=R+1
                lifted+=1
        assert R+2*H<n//2

# Arbitrary signed two-coordinate transfer without orthogonality, exact integers.
# Initial, terminal and intermediate projections all included. This checks that
# the first/last restrictions in the ring argument need no independence.
tests=0
for length in range(9):
    matrices=[((i+1,3-i),(-2-i,(i%3)-1)) for i in range(length)]
    for mask in product(range(2),repeat=length+1):
        def evolve(first,last):
            a,b=2,-3
            for i in range(length+1):
                if i:
                    ((x,y),(z,w))=matrices[i-1]
                    a,b=x*a+y*b,z*a+w*b
                status=mask[i]
                if i==first or i==last:
                    a,b=(a,0) if status==0 else (0,b)
                elif i<first or i>last:
                    a,b=(0,b) if status==0 else (a,0)
            return a,b
        full=evolve(-1,length+1)
        terms=[evolve(length+1,-1)]
        terms.extend(evolve(i,j) for i in range(length+1) for j in range(i,length+1))
        assert tuple(map(sum,zip(*terms)))==full
        tests+=1
print("Reflected walk entries",count,"lifted intervals",lifted,"signed decompositions",tests)
