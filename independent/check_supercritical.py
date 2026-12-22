"""Exact support checks for SUPERCRITICAL §§1, 3 and 4."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product

if not __debug__:
    raise RuntimeError("Use assertions")


@cache
def line_edges(support, parity):
    return tuple(sorted({i-(i-parity)%2 for i in support}))


@cache
def line_rows(support, parity, shift):
    edges = line_edges(support, parity)
    rows = []
    for x in edges:
        if x in (edges[0], edges[-1]):
            slope = Q(2, 3) if x in support and x+1 in support else -1
        else:
            slope = 0
        p = Q(2, 5) + shift*slope
        rows.append([((x,), p/2), ((x+1,), p/2), ((x,x+1), 1-p)])
    out = []
    for choices in product(*rows):
        sites = []
        prob = Q(1)
        for group, weight in choices:
            sites.extend(group)
            prob *= weight
        out.append((tuple(sites), prob))
    return out


def span(support, parity):
    edges = line_edges(support, parity)
    return (edges[-1]-edges[0])//2 + 1


@cache
def line_expectation(support, parity, shift):
    return sum(prob*Q(1, 4**span(out, 1-parity))
               for out, prob in line_rows(support, parity, shift))


def two_steps():
    shift = Q(1, 1000)
    r = Q(16, 25)
    total = 0
    gap = r*r
    for bits, parity in product(range(1, 256), (0, 1)):
        start = tuple(i for i in range(8) if bits >> i & 1)
        width = span(start, parity)
        h = Q(1, 4**width)
        first = line_expectation(start, parity, Q(0))
        assert first == h*(r if width > 1 else Q(11, 20))
        weighted = defaultdict(Q)
        second = Q(0)
        edges = line_edges(start, parity)
        left, right = edges[0], edges[-1]
        for out, prob in line_rows(start, parity, Q(0)):
            second += prob*line_expectation(out, 1-parity, shift)
            after = line_edges(out, 1-parity)
            displacement = (after[0]-left, after[-1]-right)
            weighted[displacement] += prob*Q(1, 4**span(out, 1-parity))
        if width > 1:
            assert all(weighted[d] == h*r/4 for d in product((-1, 1), repeat=2))
        gap = min(gap, r*r-second/h)
        assert second <= h*(r*r-shift/6)
        total += 1
    print(total, "line starts with both parities, minimum absolute two-step gap", gap)


def masks(n, parity):
    return [1<<i | 1<<((i+1)%n) for i in range(parity, n, 2)]


def ring_draw(support, edges):
    rows = {0: Q(1)}
    for pair in edges:
        if not pair & support:
            continue
        a = pair & -pair
        choices = [(a, Q(1, 5)), (pair-a, Q(1, 5)), (pair, Q(3, 5))]
        rows = {s | new: p*w for s,p in rows.items() for new,w in choices}
    return rows


def traced_rows(word, edges, t):
    """Expand actual deletion choices before the matching twirl."""
    rows = {(word, 0): Q(1)}
    for i in range(word.bit_length()):
        bit = 1<<i
        if not word & bit:
            continue
        rows = {(s ^ cleared, d+int(bool(cleared))): p*w
                for (s,d),p in rows.items() for cleared,w in [(0,t),(bit,(1-t)/2)]}
    for pair in edges:
        new = defaultdict(Q)
        for (s,d), p in rows.items():
            if (s & pair) in (0, pair):
                new[s,d] += p
            else:
                new[s & ~pair,d] += p*Q(2, 5)
                new[s | pair,d] += p*Q(2, 5)
        rows = new
    return rows


def ring_checks():
    tested = row_count = 0
    n = 6
    supports = range(1<<n)
    for t, parity in product((Q(1, 7), Q(13, 16), Q(1)), (0, 1)):
        terminal = {s: Q(1, 3**s.bit_count()) for s in supports}
        words = {0: Q(1)}
        for edge in masks(n, parity):
            words = {s | x: p*Q(4, 5) for s,p in words.items() for x in (0, edge)}
        for depth in range(1, 8):
            edges = masks(n, (parity+depth-1)%2)
            terminal = {s: sum(p*terminal[out]*(t**out.bit_count() if depth > 1 else 1)
                               for out,p in ring_draw(s, edges).items()) for s in supports}
            for support in supports:
                actual = sum(p*Q(1, 1<<word.bit_count()) for word,p in words.items()
                             if not support & ~word)
                assert actual == terminal[support]
                tested += 1
            next_edges = masks(n, (parity+depth)%2)
            updated = defaultdict(Q)
            for word, mass in words.items():
                crossings = sum((word & pair) not in (0, pair) for pair in next_edges)
                tilted = Q(0)
                for (out,d), prob in traced_rows(word, next_edges, t).items():
                    assert (word ^ out).bit_count() <= crossings+2*d
                    tilted += prob*Q(10, 9)**(crossings+2*d)
                    updated[out] += mass*prob
                assert tilted <= 1
                row_count += 1
            words = updated
    print(tested, "suffix support weights,", row_count, "deletion and row bounds")


if __name__ == "__main__":
    two_steps()
    ring_checks()
