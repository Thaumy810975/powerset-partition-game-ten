"""Certify the remaining nine- and ten-point powerset partition games."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement, permutations
from json import dumps, loads
from math import comb
from pathlib import Path


def submasks(mask: int):
    """Yield all submasks, including zero."""
    subset = mask
    while True:
        yield subset
        if subset == 0:
            break
        subset = (subset - 1) & mask


def profiles(n: int, q: int):
    """Represent point-type multisets up to relabeling their q terminals."""
    full = (1 << q) - 1
    compulsory = tuple(1 << i for i in range(q) for _ in range(2 if q == 3 else 1))
    relabel = []
    for perm in permutations(range(q)):
        relabel.append(
            tuple(sum(1 << perm[i] for i in range(q) if mask & (1 << i))
                  for mask in range(full + 1))
        )
    for extras in combinations_with_replacement(range(1, full + 1), n - len(compulsory)):
        if any(tuple(sorted(mapping[mask] for mask in extras)) < extras for mapping in relabel):
            continue
        yield compulsory + extras


def orbit_count(n: int, q: int) -> int:
    """Compute the number of profiles independently by Burnside's lemma."""
    extras = n - q * (2 if q == 3 else 1)
    full = (1 << q) - 1
    fixed_sum = 0
    for perm in permutations(range(q)):
        image = {
            mask: sum(1 << perm[i] for i in range(q) if mask & (1 << i))
            for mask in range(1, full + 1)
        }
        cycles = []
        while image:
            start = next(iter(image))
            current = start
            size = 0
            while True:
                current = image.pop(current)
                size += 1
                if current == start:
                    break
            cycles.append(size)
        ways = [1] + [0] * extras
        for size in cycles:
            for degree in range(size, extras + 1):
                ways[degree] += ways[degree - size]
        fixed_sum += ways[extras]
    count, remainder = divmod(fixed_sum, len(list(permutations(range(q)))))
    assert remainder == 0
    return count


def profile_bounds(types: tuple[int, ...], q: int, direct: bool):
    full = (1 << q) - 1
    memberships = [0] * (1 << len(types))
    for mask in range(1, len(memberships)):
        bit = mask & -mask
        memberships[mask] = memberships[mask ^ bit] | types[bit.bit_length() - 1]
    counts = Counter(memberships)
    contained = [
        sum(1 << i for i, kind in enumerate(types) if kind & label == kind)
        for label in range(full + 1)
    ]
    words = {
        label: [(contained[j], (-1) ** (label ^ j).bit_count()) for j in submasks(label)]
        for label in range(1, full + 1)
    }
    for label in range(1, full + 1):
        assert memberships[contained[label]] == label
        assert counts[label] > 0

    baseline = 0
    savings = [0] * (full + 1)
    for mask in range(1, len(memberships)):
        label = memberships[mask]
        missing = contained[label].bit_count() - mask.bit_count()
        baseline += missing
        if not missing:
            continue
        if direct:
            supported = sum(memberships[sub] == label for sub in submasks(mask))
        else:
            supported = sum(symbol * (1 << (mask & universe).bit_count())
                            for universe, symbol in words[label])
        savings[label] = max(savings[label], missing * supported)
    return baseline, savings, counts


def coarse_savings(m: int, q: int, savings: list[int]) -> int:
    """Bound savings using only total extras and summed terminal capacity."""
    surplus_blocks = m - ((1 << q) - 1)
    score_bound = (m - 1) // 2
    surplus_weight = q * score_bound - m - (q - 2) * (1 << (q - 1)) - 1
    assert surplus_blocks >= 0 and surplus_weight >= 0
    best_single = max(savings[1 << i] for i in range(q))
    slope_sixths = max(
        [0] + [6 * (savings[mask] - best_single) // (mask.bit_count() - 1)
               for mask in range(1, 1 << q) if mask.bit_count() >= 2]
    )
    return surplus_blocks * best_single + (surplus_weight * slope_sixths) // 6


def exact_savings(m: int, q: int, savings: list[int], counts: Counter):
    """Enumerate feasible extra block counts with each terminal's score cap."""
    full = (1 << q) - 1
    labels = sorted(range(1, full + 1), key=lambda label: (-savings[label], label))

    @cache
    def best(start: int, remaining: int, caps: tuple[int, ...]):
        if remaining == 0:
            return 0
        if start == len(labels) or sum(caps) < remaining:
            return None
        label = labels[start]
        belongs = tuple((label >> i) & 1 for i in range(q))
        maximum = min(remaining, counts[label] - 1,
                      *(caps[i] for i in range(q) if belongs[i]))
        options = []
        for extra in range(maximum + 1):
            residual = tuple(cap - extra * bit for cap, bit in zip(caps, belongs))
            tail = best(start + 1, remaining - extra, residual)
            if tail is not None:
                options.append(extra * savings[label] + tail)
        return max(options, default=None)

    cap = (m - 1) // 2 - (1 << (q - 1))
    return best(0, m - full, (cap,) * q)


def certify(direct: bool):
    results = []
    exceptions = []
    for n in (9, 10):
        # A prefix of n-3 moves leaves just three points. With 25 or more
        # blocks it succeeds. If it is absent, use the shattering bound.
        upper = n * sum(comb(n - 1, i) for i in range(n - 5))
        for q in (3, 4):
            minima = dict.fromkeys(range(25, 30))
            number = 0
            for types in profiles(n, q):
                number += 1
                baseline, savings, counts = profile_bounds(types, q, direct)
                for m in minima:
                    lower = baseline - coarse_savings(m, q, savings)
                    if lower <= upper:
                        exact = exact_savings(m, q, savings, counts)
                        exceptions.append(
                            {"n": n, "q": q, "m": m, "types": list(types),
                             "coarse_lower": lower,
                             "refined_lower": None if exact is None else baseline - exact}
                        )
                        if exact is None:
                            continue
                        lower = baseline - exact
                    assert lower > upper, (n, q, m, types, lower, upper)
                    prior = minima[m]
                    minima[m] = lower if prior is None else min(lower, prior)
            assert number == orbit_count(n, q)
            assert all(value is not None for value in minima.values())
            results.append(
                {"n": n, "q": q, "profiles": number, "upper": upper,
                 "lower_25_to_29": list(minima.values())}
            )
    return {"rows": results, "refinements": exceptions}


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--direct", action="store_true", help="count by submask enumeration")
    parser.add_argument("--record", action="store_true", help="regenerate certificate.json")
    args = parser.parse_args()
    result = certify(args.direct)
    path = Path(__file__).with_name("certificate.json")
    if args.record:
        path.write_text(dumps(result, indent=2) + "\n", encoding="utf-8")
    else:
        assert result == loads(path.read_text(encoding="utf-8")), "certificate mismatch"
    for row in result["rows"]:
        print(f"n={row['n']}, q={row['q']}: {row['profiles']} profiles, "
              f"W <= {row['upper']} required, proven W >= {row['lower_25_to_29']}")
    count = len(result["refinements"])
    print(f"PASS: exhaustive certificate with {count} exact refinements")


if __name__ == "__main__":
    main()
