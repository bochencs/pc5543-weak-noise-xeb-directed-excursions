"""Exact finite identities behind the first collision correction."""
from fractions import Fraction as F
from itertools import product

r = F(16, 25)
walls = tuple(product((-1, 1), repeat=3))


def H(d, h):
    return F(1, 4**d) + F(1, 4**h) - F(1, 4**(d+h))


for d in range(1, 33):
    assert H(d, 0) == H(0, d) == 1
    for h in range(1, 33):
        # The middle wall enters the two neighboring lengths with opposite signs.
        future = [H(d+(b-a)//2, h+(c-b)//2) for a, b, c in walls]
        assert H(d, h) == r * sum(future) / len(walls)
for length in range(2, 129):
    excess = sum((H(i-1+bit, 1)-F(1, 4))/2
                 for i in range(1, length) for bit in (0, 1))
    assert 2 * excess == F(5, 4) * (1-F(1, 4**(length-1)))
    assert -F(3, 4)-F(8, 5)*(length-1)+F(2, 5)*(F(length-1, 4)+F(5, 4)) == -F(3, 2)*length+F(5, 4)
for radius in range(1, 129):
    endpoint_sum = sum(F(1, 4**abs(j)) for j in range(-radius, radius+1))
    tail = F(2, 3*4**radius)
    assert (endpoint_sum + tail)**2 * F(9, 25) == 1
print("1024 harmonic recurrences, 127 two-end sums, 128 purity inversions passed")
