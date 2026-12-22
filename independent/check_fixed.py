"""Exact six-site finite checks for FIXED sections 2 and 4."""

from fractions import Fraction as Q
from itertools import product

N = 6
MASKS = range(1, 1 << N)
STEPS = 6
V = Q(3, 700)


def transitions(parity, t, e):
    rows = {}
    for mask in MASKS:
        active = []
        for i in range(parity, N, 2):
            left = 1 << i
            right = 1 << ((i + 1) % N)
            k = (mask & (left | right)).bit_count()
            if k:
                dp = -V if k == 1 else 2*V/3
                p = Q(2, 5) + e*dp
                active.append(((left, t*p/2, t*dp/2),
                               (right, t*p/2, t*dp/2),
                               (left | right, t*t*(1-p), -t*t*dp)))
        row = []
        for selection in product(*active):
            mass, derivative = Q(1), Q(0)
            dest = 0
            for submask, prob, slope in selection:
                assert prob > 0
                dest |= submask
                derivative = derivative*prob + mass*slope
                mass *= prob
            row.append((dest, mass, derivative))
        rows[mask] = row
    return rows


def check_geometry(layers):
    checks = 0
    for parity in range(2):
        for initial in MASKS:
            costs = {initial: 0}
            harmonic = Q(0)
            for length in range(1, STEPS + 1):
                layer = layers[(length-1+parity) % 2]
                harmonic += Q(1, length)
                new_costs = {}
                for src, cost in costs.items():
                    for dst, _, _ in layer[src]:
                        new_costs[dst] = min(new_costs.get(dst, N*length+1), cost + dst.bit_count())
                for dst, cost in new_costs.items():
                    sites = [i for i in range(N) if dst >> i & 1]
                    gaps = [b-a for a,b in zip(sites, sites[1:] + [sites[0]+N])]
                    charge = sum(min(gap, length) for gap in gaps) - length
                    assert 0 <= charge <= 2*cost
                    assert 2*cost >= harmonic*len(sites)
                    assert 3*cost >= harmonic*initial.bit_count()
                    checks += 1
                costs = new_costs
    return checks


def ordering(values, rho):
    checks = 0
    for mask in MASKS:
        for site in range(N):
            enlarged = mask | (1 << site)
            if enlarged != mask:
                assert values[enlarged] <= rho*values[mask]
                checks += 1
    return checks


def check_tilt(t, e, layers):
    p1, p2 = Q(2, 5)-e*V, Q(2, 5)+2*e*V/3
    entries = p1/6, p2/6, (1-p1)/9, (1-p2)/9
    ratio = max(entries)/min(entries)
    rho = t*ratio
    assert rho < 1
    decay = V*(1-rho)**2/(1+3*rho/2)
    comparisons = 0
    for parity in range(2):
        f = {mask: Q(int(mask.bit_count() == 1), N) for mask in MASKS}
        df = dict.fromkeys(MASKS, Q(0))
        for depth in range(1, STEPS+1):
            g = dict.fromkeys(MASKS, Q(1))
            for j in range(depth-1, -1, -1):
                layer = layers[(parity+j) % 2]
                weighted = {m: g[m]*t**m.bit_count() for m in MASKS}
                comparisons += ordering(weighted, rho)
                g = {m: sum(p*g[o] for o,p,_ in layer[m]) for m in MASKS}
            layer = layers[(parity+depth-1) % 2]
            new_f = dict.fromkeys(MASKS, Q(0))
            new_df = dict.fromkeys(MASKS, Q(0))
            for m in MASKS:
                for o,p,dp in layer[m]:
                    new_f[o] += p*f[m]
                    new_df[o] += p*df[m] + dp*f[m]
            f, df = new_f, new_df
            total = sum(f.values())
            assert all(g[1 << i] == total for i in range(N))
            assert max(g.values()) <= ratio*total
            assert sum(df.values()) <= -depth*decay*total
            per_string = {m: f[m]/3**m.bit_count() for m in MASKS}
            comparisons += ordering(per_string, rho)
    return comparisons


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Use assertions")
    comparisons = 0
    for t, e in product((Q(1, 2), Q(9, 10)), (Q(0), Q(1, 2), Q(1))):
        layers = [transitions(parity,t,e) for parity in range(2)]
        comparisons += check_tilt(t,e,layers)
    print(f"{comparisons} ordered pairs, {6*2*STEPS} exact derivative tests")
    print(f"{check_geometry(layers)} minimum path costs")
