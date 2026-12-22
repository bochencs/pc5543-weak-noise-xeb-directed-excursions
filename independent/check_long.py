"""Finite exact checks of the interval counts in LONG Sections 1 and 2."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb


def runs(mask, n):
    changes = [i for i in range(n) if (mask >> i ^ mask >> ((i-1) % n)) & 1]
    if not changes:
        return []
    starts = [i for i in changes if mask >> i & 1]
    intervals = []
    for i in starts:
        block = 0
        while mask >> i & 1:
            block |= 1 << i
            i = (i + 1) % n
        intervals.append(block)
    assert sum(intervals) == mask and len(changes) == 2 * len(intervals)
    return intervals


def transitions(n):
    # An incoming mask is constant on the pairs straddling zero.
    full = (1 << n) - 1
    counts = Counter()
    encoded = set()
    for bits in product((0, 1), repeat=n // 2):
        initial = sum(bits[(i+1) % n // 2] << i for i in range(n))
        if initial in (0, full):
            continue
        k = len(runs(initial, n))
        # Enumerate actual gate choices without moving wall labels.
        changed = [i for i in range(0, n, 2) if (initial >> i) & 3 in (1, 2)]
        assert len(changed) == 2*k
        for targets in product((0, 3), repeat=2*k):
            output = initial
            destinations = defaultdict(list)
            for site, target in zip(changed, targets):
                old = (initial >> site) & 3
                output ^= (old ^ target) << site
                direction = 1 if (old & 1) == (target & 1) else -1
                destinations[(site + 1 + direction) % n].append(direction)
            l = len(runs(output, n))
            assert l <= k
            assert all(len(row) <= 2 for row in destinations.values())
            singles = {i for i, row in destinations.items() if len(row) == 1}
            assert singles == {i for i in range(n)
                               if (output >> i ^ output >> ((i-1) % n)) & 1}
            collisions = sorted(i for i, row in destinations.items() if len(row) == 2)
            assert len(collisions) == k - l
            # At a double arrival both directions are forced.
            code = (output, tuple(collisions), tuple(destinations[i][0] for i in sorted(singles)))
            assert code not in encoded, (n, initial, output, targets)
            encoded.add(code)
            delta = initial.bit_count() - output.bit_count()
            assert abs(delta) <= 2*k and delta % 2 == 0
            if output == full:
                assert initial.bit_count() >= n - 2*k
            if l == k:
                counts[output, k, k+delta//2] += 1
    for (output, k, j), count in counts.items():
        assert count <= comb(2*k, j), (n, output, k, j, count)
    return len(encoded), len(counts)


def enlargements(n):
    full = (1 << n) - 1
    touched = {i: 3 << (i//2 * 2) for i in range(n)}
    masks = {mask: len(runs(mask, n)) for mask in
             (sum(3 * bit << (2*j) for j, bit in enumerate(bits))
              for bits in product((0, 1), repeat=n // 2)) if mask != full}
    blocks = {mask: runs(mask, n) for mask in masks}
    counts = Counter()
    total = 0
    for r in range(1, 4):
        for points in combinations(range(n), r):
            added = 0
            for point in points:
                added |= touched[point]
            for mask, k in masks.items():
                total += 1
                enlarged = mask | added
                if enlarged == full:
                    assert mask.bit_count() >= n - 2*r
                    continue
                l = masks[enlarged]
                assert l <= k+r
                forced = [run for run in blocks[enlarged] if not run & mask]
                assert len(forced) >= l-k
                assert all(run.bit_count() <= 2*r and
                           any(run >> point & 1 for point in points) for run in forced)
                counts[enlarged, k, r] += 1
    for (enlarged, k, r), count in counts.items():
        l = masks[enlarged]
        t = max(l-k, 0)
        # Choose t runs and a label site per run, remaining sites freely.
        bound = comb(l, t) * (2*r)**t * comb(n, r-t) * 2**r
        assert count <= bound
    return total, len(counts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    comparisons = [transitions(n) for n in range(4, 21, 2)]
    additions = [enlargements(n) for n in range(4, 17, 2)]
    print(sum(x for x, _ in comparisons), "wall moves,",
          sum(x for _, x in comparisons), "no-collision coefficients,",
          sum(x for x, _ in additions), "label enlargements,",
          sum(x for _, x in additions), "enlargement multiplicities")
