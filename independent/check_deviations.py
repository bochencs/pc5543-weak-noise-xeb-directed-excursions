"""Exact support transfer against the first-layer tilt formula.

All later two-qubit Haar gates act on Pauli supports independently.
This calculation uses no swap transfer to obtain the left hand sides.
"""
from collections import defaultdict
from fractions import Fraction as F


def support_counts(n, time, site):
    # The omitted first layer is tested in its tilted distribution.
    counts = {1 << site: 1}
    denominator = 1
    for layer in range(time, 1, -1):
        for left in range((layer - 1) % 2, n, 2):
            first = 1 << left
            second = 1 << ((left + 1) % n)
            both = first | second
            updated = defaultdict(int)
            for mask, count in counts.items():
                if mask & both:
                    rest = mask & ~both
                    updated[rest | first] += count
                    updated[rest | second] += count
                    updated[rest | both] += 3 * count
                else:
                    updated[mask] += 5 * count
            counts = updated
            denominator *= 5
    assert 0 not in counts and sum(counts.values()) == denominator
    by_shape = defaultdict(int)
    for mask, count in counts.items():
        doubles = (mask & (mask >> 1) & 0x55555555).bit_count()
        singles = mask.bit_count() - 2 * doubles
        by_shape[singles, doubles] += count
    return by_shape, denominator


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    p0 = F(4, 5)
    tested = 0
    for n in range(6, 17, 2):
        # K0 row for an interval of one pair, killed at length zero.
        row = {1: F(1)}
        for time in range(1, n // 2 + 1):
            for site in (0, 1, n - 1):
                counts, denominator = support_counts(n, time, site)
                for p in (F(1, 2), F(3, 5), F(7, 9), p0, F(9, 10), F(1)):
                    single = (2 * p - 1) / 3
                    double = (3 - 6 * single) / 9
                    measured = sum(weight * single**a * double**b
                                   for (a, b), weight in counts.items()) / denominator
                    if time == 1:
                        predicted = single
                    else:
                        predicted = F(4, 15) * sum(
                            mass * (p**2 - F(1, 4**length))
                            for length, mass in row.items()
                        )
                    assert measured == predicted, (n, time, site, p, measured, predicted)
                    tested += 1
            if time >= 2:
                updated = defaultdict(F)
                for length, mass in row.items():
                    for offset, weight in ((-1, 4), (0, 8), (1, 4)):
                        if length + offset > 0:
                            updated[length + offset] += mass * F(weight, 25)
                row = updated

    # Absolute row sum of K0 is below one. The displayed Green row
    # decays geometrically and satisfies the inverse equation.
    def green(length):
        return F(25, 4 ** (length + 1)) if length > 0 else F(0)

    for length in range(1, 51):
        assert F(17, 25) * green(length) - F(4, 25) * (
            green(length - 1) + green(length + 1)
        ) == (length == 1)
    green_sum = green(1) / (1 - F(1, 4))
    shifts = 0
    for k in range(-300, 201):
        h = F(k, 1000)
        shift = F(3, 2) * (2 * h / 3 + F(4, 15) * green_sum * ((p0 + h)**2 - p0**2))
        assert shift == 7 * h / 3 + 5 * h**2 / 6
        shifts += 1

    # Check the conditional density tilt of p through its first two moments.
    moments = [sum(F(3, 2*j + 3) * coefficient
                   for j, coefficient in enumerate(coefficients)) / 2**power
               for power, coefficients in enumerate(((1,), (1, 1), (1, 2, 1)))]
    assert moments[1] == p0 and moments[2] - p0**2 == F(3, 175)
    print(tested, "Pauli support comparisons,", shifts, "shift identities,",
          "50 Green row equations, first-layer variance", moments[2] - p0**2)
