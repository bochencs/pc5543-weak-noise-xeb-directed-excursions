"""Check the finite gap classification and the rational one-sided inequalities."""
from fractions import Fraction as Q
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Use assertions")


def check_gaps(depth, cutoff, threshold):
    assert depth > cutoff * (cutoff + 1)
    assert cutoff < threshold < depth/4
    counts = [0]*4
    for occupied in range(cutoff+1):
        for times in combinations(range(1, depth+1), occupied):
            gaps = tuple(y-x for x, y in zip((0,)+times, times+(depth,)))
            excluded = [i for i, gap in enumerate(gaps)
                        if cutoff < gap < threshold]
            for mask in range(1, 1 << (occupied+1)):
                idle = [i for i in range(occupied+1) if mask >> i & 1]
                active_duration = depth - sum(gaps[i] for i in idle)
                if not excluded:
                    if all(gaps[i] < threshold or i in idle for i in range(occupied+1)):
                        assert active_duration <= cutoff*(cutoff+1)
                        counts[0] += 1
                    else:
                        assert active_duration >= threshold
                        counts[1] += 1
                    continue
                if active_duration > cutoff:
                    continue
                # Two adjacent idle gaps would enclose just one occupied time.
                if any(right-left == 1 for left,right in zip(idle, idle[1:])):
                    continue
                for idx in excluded:
                    assert idx in idle
                    position = idle.index(idx)
                    assert position > 0 or position+1 < len(idle)
                    # A closed block lies between this and the adjacent idle gap.
                    if position > 0:
                        first, last = idle[position-1], idx-1
                    else:
                        first, last = idx, idle[position+1]-1
                    assert first < last and times[last]-times[first] <= cutoff
                    counts[2] += 1
                    counts[3] += times[-1] == depth
    assert min(counts) > 0
    return counts


def check_scores():
    cases = 0
    # The oracle probabilities and the tests may vanish on individual atoms.
    scores = [tuple(Q(3*j, 7)-1 for j in (r,s,7-r-s))
              for r in range(8) for s in range(8-r)]
    for lam in (Q(1,197), Q(2,7), Q(99,100)):
        for x,z in product(scores, repeat=2):
            cost = sum(a*a/(1+lam*a) for a in z)
            deficit = sum(1-(1+a)/(1+lam*a) for a in z)
            assert deficit == lam*(1-lam)*cost
            dual = sum(b*b*(1+lam*a) for b,a in zip(x,z))
            assert sum(a*b for a,b in zip(x,z))**2 <= cost*dual
            cases += 1
    return cases


if __name__ == "__main__":
    print("Gap counts (short, long, excluded, excluded with last gap zero)")
    print(check_gaps(27, 4, 6))
    print("Rational score tests", check_scores())
