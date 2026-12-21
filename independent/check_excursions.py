"""Finite integer comparison of the position-resolved Pauli and swap transfers."""
from collections import defaultdict
from functools import cache
from itertools import product


# A Pauli uses a pair of binary masks. The low mask records bit flips.
n = 4
d = 1 << n
universe = d - 1
support = [(p | p >> n) & universe for p in range(d*d)]


@cache
def rows(parity):
    # A matching heat bath is uniform on strings with matching pair activities.
    if parity is None:
        edges = (universe,)
    else:
        edges = tuple(1 << j | 1 << ((j+1) % n) for j in range(parity, n, 2))
    groups = defaultdict(list)
    for p in range(d*d):
        groups[tuple(bool(support[p] & e) for e in edges)].append(p)
    denominator = 1
    for e in edges:
        denominator *= 4**e.bit_count()-1
    return edges, tuple(groups.values()), denominator


@cache
def swap_transfer(word, twisted_sites, parity):
    # Use the traces rather than the tabulated coefficients.
    edges, _, _ = rows(parity)
    result = {0: 1}
    for edge in edges:
        swapped = word & edge
        dim = 1 << edge.bit_count()
        trace = dim*dim >> swapped.bit_count()
        swap_trace = 0 if twisted_sites & swapped else dim << swapped.bit_count()
        identity = trace-swap_trace//dim
        exchange = swap_trace-trace//dim
        assert abs(identity)+abs(exchange) <= dim*dim-1
        result = {mask | bit: value*factor for mask, value in result.items()
                  for bit, factor in [(0, identity), (edge, exchange)] if factor}
    return result


def advance(paulis, words, label, parity, reached):
    edges, groups, denominator = rows(parity)
    out = [0]*len(paulis)
    for group in groups:
        v = sum(paulis[p ^ label] for p in group) * (denominator // len(group))
        for p in group:
            out[p] = v
    if reached is not None:
        if out[0]:
            assert not (support[label] & ~reached)
        reached |= support[label]
        if parity is None:
            reached = None
        else:
            reached = sum(e for e in edges if e & reached)
            assert all(not v or not (support[p] & ~reached) for p, v in enumerate(out))

    result = defaultdict(int)
    for word, mass in words.items():
        for key, value in swap_transfer(word, support[label], parity).items():
            result[key] += value*mass
    # Kill identity after this label. The twirl preserves its coefficient.
    result[universe] -= out[0]
    out[0] = 0
    # Multiply by d so no denominator remains in S_F's Pauli expansion.
    decoded = [sum((v << f.bit_count()) for f,v in result.items() if not mask & f)
               for mask in range(d)]
    assert all(decoded[support[p]] == d*v for p, v in enumerate(out))
    return out, dict(result), reached


def endpoint(paulis, words, label, reached):
    # Insert the last label with no following layer, retaining separate return mass.
    actual = sum(paulis[p ^ label] for p in range(0, d*d, d))
    predicted = sum(value for word, value in words.items() if not word & label)
    assert predicted == actual
    mass = sum((value << word.bit_count()) for word, value in words.items()
               if not word & support[label])
    assert mass == d*paulis[label]
    if reached is not None and mass:
        assert not (support[label] & ~reached)


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    start = ([1]+[0]*(d*d-1), {universe:1}, 0)
    labels = [1, 8, 16, 33, 51, 128, 255]
    matched = 0
    terminal = 0
    for label in range(1,d*d):
        endpoint(*start[:2], label, start[2])
        terminal += 1
        for parity in (0, 1, None):
            paulis, words, reached = advance(*start[:2], label, parity, start[2])
            matched += 1
            for last in [0]+labels:
                endpoint(paulis, words, last, reached)
                terminal += 1
    # Both temporal orientations, two local matching parities, intermediate
    # returns, global replacements, and a possibly empty final strip.
    for first, middle, third in product(labels, [0]+labels, [0]+labels):
        for start_parity, replacements in product((0, 1), range(8)):
            paulis, words, reached = start
            for i, label in enumerate((first, middle, third)):
                parity = None if replacements >> i & 1 else (start_parity + i) % 2
                paulis, words, reached = advance(paulis, words, label, parity, reached)
                matched += 1
            for last in [0]+labels:
                endpoint(paulis, words, last, reached)
                terminal += 1
    print(f"{n} sites, {matched} twirl comparisons, {terminal} terminal comparisons")


if __name__ == '__main__':
    check()
