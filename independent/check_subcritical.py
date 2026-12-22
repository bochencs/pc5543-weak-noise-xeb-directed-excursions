"""Exact finite tests of the separated-pattern approximation in SUBCRITICAL.

Two remote two-qubit cells use integer rotations divided by five. All other
gates are identity. Spectators are traced out up to the first forced scalar
projection and are maximally mixed afterwards. The full calculation uses
a 16-by-16 cross matrix. The product calculation uses single-cell vectors.
"""
from fractions import Fraction
from collections import defaultdict
from itertools import combinations, groupby, permutations
from math import factorial, prod

if not __debug__:
    raise RuntimeError("Use assertions")

M = 6
duration = M * (M+1)
depth = 3201
ring = 400
# Use sites 0, 1, 200, 201 on the ring. Labels carry t, compressed site, axis.
# The axis is X^x Z^z, including a harmless phase for Y.
labels = (
    (1, 1, 1), (3, 0, 2), (3, 2, 2),
    (1000, 0, 1), (1001, 1, 3), (1003, 1, 1), (1004, 0, 2),
    (2002, 2, 2), (2005, 3, 2),
    (3198, 0, 1), (3198, 2, 2), (3201, 3, 2)
)
# On even matching layers the common Pauli is simply applied after identity.
interior_common = ((2, 0, 1), (1002, 1, 2), (2004, 3, 1), (3200, 3, 2))
gate_times = (1, 3, 1001, 1003, 2003, 2005, 3199, 3201)


def rotations(time, cell):
    if time not in gate_times:
        return ()
    k = (time//2 + cell) % 4
    return ((k, k ^ 3), (k ^ 1, k), (k ^ 2, k ^ 1))


def physical(site):
    return (site // 2)*(ring//2) + site % 2


def direct(pattern, common, expanded):
    """Compute d times the projected cross operator, without factoring cells."""
    d = 16
    initial = [[d if i == j == 0 else 0 for j in range(d)] for i in range(d)]
    paths = [initial]
    denominator = 1
    previous = 0
    schedule = sorted(set(gate_times) | {t for t, _, _ in common})
    for time, group in groupby(pattern + ((depth, 0, 0),), key=lambda e: e[0]):
        # A terminal label belongs before a separate last strip of length zero.
        events = tuple(group)
        for tick in schedule:
            if not previous < tick <= time:
                continue
            for cell in (0, 1):
                for left, right in rotations(tick, cell):
                    for matrix in paths:
                        for _ in range(2):
                            for outside in range(4):
                                indices = [(x << (2*cell)) + (outside << (2-2*cell))
                                           for x in range(4)]
                                a, b = indices[left], indices[right]
                                u, v = matrix[a], matrix[b]
                                matrix[a] = [3*x-4*y for x, y in zip(u, v)]
                                matrix[b] = [4*x+3*y for x, y in zip(u, v)]
                                for c in indices:
                                    if c != a and c != b:
                                        matrix[c] = [5*x for x in matrix[c]]
                            matrix[:] = map(list, zip(*matrix))
                    denominator *= 25
            for when, site, axis in common:
                if when == tick:
                    for matrix in paths:
                        for _ in range(2):
                            multiply_rows(matrix, site, axis)
                            matrix[:] = map(list, zip(*matrix))
        previous_gap = time-previous
        previous = time
        for _, site, axis in events:
            if axis == 0 and len(events) > 1:
                previous_gap = 0
            if previous_gap is not None and (expanded or previous_gap > M):
                result = []
                for matrix in paths:
                    trace = sum(matrix[i][i] for i in range(d))
                    if trace:
                        result.append([[trace if i == j else 0 for j in range(d)]
                                      for i in range(d)])
                    if previous_gap <= M:
                        traceless = [[d*x - (trace if i == j else 0)
                                      for j, x in enumerate(row)]
                                     for i, row in enumerate(matrix)]
                        if any(map(any, traceless)):
                            result.append(traceless)
                paths = result
                denominator *= d
            previous_gap = None
            if axis:
                for matrix in paths:
                    multiply_rows(matrix, site, axis)
    diagonal = [sum(matrix[i][i] for matrix in paths) for i in range(d)]
    return Fraction(sum(x*x for x in diagonal), d*denominator**2)


def multiply_rows(matrix, site, axis):
    if axis & 2:
        for i, row in enumerate(matrix):
            if i & (1 << site):
                matrix[i] = [-x for x in row]
    if axis & 1:
        matrix[:] = [matrix[i ^ (1 << site)] for i in range(len(matrix))]


def scalar(obj, common):
    """Return the isolated squared overlap via four propagated basis vectors."""
    start, site, _ = obj[0]
    cell = site//2
    end = obj[-1][0]
    left = start <= M
    right = start >= depth-M
    low, high = (0, end) if left else (start, depth if right else end)
    columns = []
    for j in range(4):
        col = [int(x == j) for x in range(4)]
        scale = 1
        for tick in range(low+1, high+1):
            for a, b in rotations(tick, cell):
                u, v = col[a], col[b]
                col = [5*x for x in col]
                col[a], col[b] = 3*u-4*v, 4*u+3*v
                scale *= 5
            for when, pos, p in common:
                if when == tick and pos//2 == cell:
                    bit = 1 << (pos % 2)
                    col = [x*(-1 if p & 2 and i & bit else 1) for i,x in enumerate(col)]
                    if p & 1:
                        col = [col[i ^ bit] for i in range(4)]
        columns.append(col)

    def pauli(label, out, inp):
        _, pos, p = label
        bit = 1 << (pos % 2)
        if out != inp ^ (bit if p & 1 else 0):
            return 0
        return -1 if p & 2 and inp & bit else 1

    if left:
        v = columns[0]
        x = sum(v[i]*pauli(obj[0], i, j)*v[j] for i in range(4) for j in range(4))
        return Fraction(x*x, scale**4)
    def evolved(i, j):
        return sum(columns[k][i]*pauli(obj[0], k, l)*columns[l][j]
                   for k in range(4) for l in range(4))
    if right:
        return Fraction(sum(evolved(i, i)**2 for i in range(4)), 4*scale**4)
    x = sum(pauli(obj[-1], i, j)*evolved(j, i) for i in range(4) for j in range(4))
    return Fraction(x*x, 16*scale**4)


def run():
    # The candidate list determines the product side. The projection side
    # recovers the collection using the actual cutoff on successive gaps.
    objects = [(e,) for e in labels if min(e[0], depth-e[0]) <= M]
    for a, b in combinations(labels, 2):
        if min(a[0], depth-b[0]) <= 20*(duration+1):
            continue
        if 0 < b[0]-a[0] <= M and abs(physical(a[1])-physical(b[1])) <= b[0]-a[0]:
            objects.append((a, b))

    def admissible(collection):
        if sum(map(len, collection)) > M:
            return False
        for a, b in combinations(collection, 2):
            if len(a) == len(b) == 2:
                if min(abs(x[0]-y[0]) for x in a for y in b) <= 20*(duration+1):
                    return False
            if len(a) == len(b) == 1 and abs(a[0][0]-b[0][0]) <= M:
                sep = abs(physical(a[0][1])-physical(b[0][1]))
                if min(sep, ring-sep) <= 4*(duration+1):
                    return False
        return True

    weights = {}
    ordered_weights = defaultdict(Fraction)
    odds = Fraction(1, 800)
    activities = {obj: odds**len(obj)*scalar(obj, interior_common) for obj in objects}
    compared = expanded = positive = simultaneous = terminal = 0
    for k in range(M+1):
        for collection in combinations(objects, k):
            if not admissible(collection):
                continue
            pattern = tuple(sorted(e for obj in collection for e in obj))
            assert pattern not in weights
            reconstructed = []
            for e in pattern:
                if reconstructed and e[0]-reconstructed[-1][-1][0] <= M:
                    reconstructed[-1].append(e)
                else:
                    reconstructed.append([e])
            recovered = []
            for group in reconstructed:
                if group[0][0] <= M or group[-1][0] >= depth-M:
                    recovered += [(e,) for e in group]
                else:
                    recovered.append(tuple(group))
            assert sorted(recovered) == sorted(collection)
            for objects_in_order in permutations(collection):
                indices = tuple(sorted(e for obj in objects_in_order for e in obj))
                term = prod(activities[obj] for obj in objects_in_order)
                ordered_weights[indices] += Fraction(term, factorial(k))
            values = []
            for common in (interior_common,
                           interior_common+tuple((t, s, (axis % 3)+1) for t,s,axis in pattern)):
                actual = direct(pattern, common, False)
                expected = prod(scalar(obj, common) for obj in collection)
                assert actual == expected, (pattern, actual, expected)
                assert direct(pattern, common, True) == expected
                expanded += 1
                values.append(actual)
                compared += 1
            assert values[0] == values[1]
            weights[pattern] = values[0]*odds**len(pattern)
            positive += values[0] > 0
            simultaneous += len({p[0] for p in pattern}) < len(pattern)
            terminal += any(t == depth for t,_,_ in pattern)
    assert weights == ordered_weights
    print(len(weights), "distinct patterns,", compared, "cross matrices,", expanded,
          "explicit projection sums,", positive, "positive,", simultaneous,
          "simultaneous,", terminal, "zero final strip")
    assert positive and simultaneous and terminal and expanded


if __name__ == "__main__":
    run()
