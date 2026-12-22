"""Compare the terminal estimate with the full killed transfer on small rings."""

from itertools import product
from math import comb, exp


def killed_rows(pair_count, u):
    t = 1 - u
    empty = (1.0, 0.0)
    crossed = (2 * t / 5 + u / 2, 2 * t / 5)
    full = (2 * t * u / 5 + u * u / 4, t * t + 2 * t * u / 5)
    rows = []
    masks = list(product((0, 1), repeat=pair_count))[1:-1]
    for word in masks:
        edges = [(empty, crossed, full)[word[i - 1] + word[i]]
                 for i in range(pair_count)]
        row = []
        for output in masks:
            mass = 25.0 / 16.0
            for edge, bit in zip(edges, output):
                mass *= edge[bit]
            row.append(mass)
        rows.append(row)
    return masks, rows


def check():
    cases = 0
    worst = 0.0
    for pair_count in range(2, 8):
        for u in (0.001, 0.004, 0.01, 0.025):
            masks, rows = killed_rows(pair_count, u)
            survival = [1.0] * len(rows)
            for s in range(1, min(36, int(0.25 / u)) + 1):
                survival = [sum(w * p for w, p in zip(row, survival))
                            for row in rows]
                for mask, true_mass in zip(masks, survival):
                    l = sum(mask)
                    clean = sum(comb(2 * s, s + i)
                                for i in range(max(1 - l, -s), min(l, s) + 1))
                    exponent = s * u * (1 - l) + u**2 * s * (s - 1) * (2 * s - 1) / 24
                    upper = exp(exponent) * clean / 4**s
                    ratio = true_mass / upper
                    if ratio > 1 + 1e-12:
                        raise AssertionError((mask, u, s, true_mass, upper))
                    worst = max(worst, ratio)
                    cases += 1
    print(f'{cases} comparisons, largest ratio {worst:.12f}')


if __name__ == '__main__':
    check()
