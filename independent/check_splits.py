"""Exact combinatorial and contraction tests for independent/AUDIT.md (lines 56-58).

Use scalar/traceless binary coordinates per occupied site. Generic integer
label maps mix these sectors. This tests the projection expansion independently
of the choice of ordinary unitary gates, which are identity in this test.
"""
from collections import defaultdict
from functools import cache
from itertools import product
from math import prod

if not __debug__:
    raise RuntimeError("Enable assertions")

circumference = 40
sites = (0, 5, 12, 28)
depth = 3


@cache
def duration(block):
    labels, boundary = block
    end = depth if boundary else labels[-1][0]
    return end - labels[0][0]


@cache
def active(block):
    labels, boundary = block
    start = labels[0][0]
    # Include a marker in position depth for a terminal R.
    return ((1 << (duration(block)+int(boundary)))-1) << start


def union(blocks):
    mask = 0
    for block in blocks:
        mask |= active(block)
    return mask


@cache
def cut_into_blocks(labels, boundary):
    """All local choices with scalar cuts, possibly terminating in R."""
    if not labels:
        return ((),)
    choices = [( (labels, True), )] if boundary else []
    for end in range(1, len(labels)+1):
        if end < len(labels) and labels[end-1][0] == labels[end][0]:
            continue
        if labels[end-1][0] == labels[0][0]:
            continue  # a one-time closed block is zero
        for suffix in cut_into_blocks(labels[end:], boundary):
            choices.append(((labels[:end],False),)+suffix)
    return tuple(choices)


@cache
def direct(block):
    """Independent contraction imposing the whole-space projection at each gap."""
    labels, boundary = block
    amplitudes = {0: 1}
    for t in sorted({t for t, _ in labels}):
        for time, site in labels:
            if time != t:
                continue
            bit = 1 << sites.index(site)
            new = defaultdict(int)
            for mask, value in amplitudes.items():
                # Generic symmetric two-coordinate label with zero scalar entry.
                new[mask ^ bit] += (2 + (site+t) % 3)*value
                if mask & bit:
                    new[mask] += (1 + (site+2*t) % 5)*value
            amplitudes = new
        if boundary or t != labels[-1][0]:
            amplitudes.pop(0, None)
    if boundary:
        return sum(amplitudes.values())
    else:
        return amplitudes.get(0, 0)


@cache
def split(block):
    labels, boundary = block
    limit = 2*(duration(block)+1)
    components = []
    for label in labels:
        close = []
        for component in components:
            if any(min(abs(label[1]-s), circumference-abs(label[1]-s)) <= limit
                   for _, s in component):
                close.append(component)
        components = [part for part in components if part not in close]
        components.append([label]+[item for part in close for item in part])
    if len(components) == 1:
        return ((block,),), 0

    collected = []
    levels = 1
    choices = [cut_into_blocks(tuple(sorted(group)), boundary) for group in components]
    for assignment in product(*choices):
        children = tuple(child for group in assignment for child in group)
        if union(children) != active(block):
            continue
        families = []
        for child in children:
            expansions, level = split(child)
            levels = max(levels, 1+level)
            families.append(expansions)
        for family in product(*families):
            leaves = tuple(sorted(leaf for group in family for leaf in group))
            assert union(leaves) == active(block)
            assert all(duration(leaf) <= duration(block) for leaf in leaves)
            assert sum(map(duration, leaves)) >= duration(block)
            assert tuple(sorted(label for leaf,_ in leaves for label in leaf)) == labels
            collected.append(leaves)
    assert len(set(collected)) == len(collected)
    assert direct(block) == sum(prod(map(direct, leaves)) for leaves in collected), block
    return tuple(collected), levels


def run():
    spacetime = tuple(product(range(1,depth+1), sites))
    factors = 0
    multi = 0
    terms = 0
    final_marker = 0
    for bits in range(1,1 << len(spacetime)):
        labels = tuple(label for j, label in enumerate(spacetime) if bits >> j & 1)
        reverse = tuple(sorted((depth-t, site) for t, site in labels))
        for events, boundary in [(labels,False), (labels,True), (reverse,True)]:
            block = (events,boundary)
            leaves, levels = split(block)
            factors += 1
            terms += len(leaves)
            if levels >= 2 and leaves:
                multi += 1
            if boundary and events[0][0] == depth:
                assert active(block) == 1 << depth
                final_marker += 1
            # Check uniqueness across different local cuts, not just within one.
            seen = set()
            for row in cut_into_blocks(events, boundary):
                for family in product(*(split(child)[0] for child in row)):
                    parts = tuple(sorted(leaf for group in family for leaf in group))
                    assert parts not in seen
                    seen.add(parts)
                    assert union(parts) == union(row)
    print("blocks",factors,"terms",terms,"nested splits with survivors",multi,
          "zero terminal lengths",final_marker)
    assert multi > 0 and final_marker > 0


if __name__ == '__main__':
    run()
