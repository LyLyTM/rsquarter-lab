"""Benchmarks for rsquarter-lab: 8 tables, deterministic, stdlib only.

Run: python3 -m benchmarks.bench
"""

import math
from itertools import combinations

from rsquarter.core import (
    antipodal_quotient, census_n4, check_partition_bitmask,
    check_partition_bruteforce, classes_of, cube, disjoint_union,
    drop_classes, exact_cover_count, induced_matching_census, k4_copies,
    max_t_exact, nonedge_colour_unions, separating_colours,
    sequential_greedy, summary,
)


def row(label, n, colouring):
    s = summary(n, colouring)
    ok = check_partition_bruteforce(n, colouring) and \
        check_partition_bitmask(n, colouring)
    print(f"{label:34s} N={n:4d} t={s['t']:3d} Var={float(s['var']):7.4f} "
          f"lhs={s['lhs']:8.4f} rhs={s['rhs']:8.4f} "
          f"slack={s['rhs'] - s['lhs']:7.4f} H={s['entropy']:6.3f} "
          f"valid={ok}")
    return s


def main():
    print("== Table 1: antipodal quotient of Q_{2u+1} attains the bound ==")
    for u in (1, 2, 3, 4):
        n, colouring = antipodal_quotient(u)
        row(f"quotient u={u}", n, colouring)

    print("\n== Table 2: cube before quotienting, disjoint unions ==")
    for d in (3, 4, 5, 6, 7):
        n, colouring = cube(d)
        row(f"cube Q_{d}", n, colouring)
    row("2 x quotient u=2", *disjoint_union([antipodal_quotient(2)] * 2))
    row("3 x quotient u=2", *disjoint_union([antipodal_quotient(2)] * 3))
    row("K4 copies N=24", *k4_copies(24))

    print("\n== Table 3: uniqueness at the extremal graph ==")
    for u in (2, 3):
        n, colouring = antipodal_quotient(u)
        counts, nodes = induced_matching_census(n, colouring, n // 4)
        print(f"u={u} N={n}: induced matchings of size {n // 4}: "
              f"{counts[n // 4]} (= t, the colour classes), "
              f"size {n // 4 + 1}: {counts[n // 4 + 1]}, "
              f"census nodes={nodes}")
    n, colouring = antipodal_quotient(2)
    count, matchings, nodes = exact_cover_count(n, colouring)
    print(f"exact covers of the u=2 edge set: {count} "
          f"({matchings} candidate classes, {nodes} nodes)")

    print("\n== Table 4: small N, exact search ==")
    violations, equality, worst = census_n4()
    print(f"N=4 census of 64 labelled graphs: violations={violations}, "
          f"equality graphs={len(equality)} (K4), worst lhs={worst[0]:.4f}")
    colouring, nodes = max_t_exact(8, 7)
    print(f"N=8, t=7: {'found' if colouring else 'impossible'} "
          f"({nodes} nodes); bound allows t <= 8")
    colouring, nodes = max_t_exact(8, 6)
    print(f"N=8, t=6: {'found' if colouring else 'impossible'} "
          f"({nodes} nodes) -> max t at N=8 is 6")
    colouring, nodes = max_t_exact(12, 7)
    s = summary(12, colouring)
    print(f"N=12, t=7: found ({nodes} nodes), Var={float(s['var']):.4f}, "
          f"lhs={s['lhs']:.4f}, rhs={s['rhs']:.4f} "
          f"(K4-copies baseline t=6)")

    print("\n== Table 5: degree variance term ==")
    n, colouring = antipodal_quotient(3)
    cols = sorted(classes_of(colouring), key=repr)
    for k in range(0, 7):
        reduced = drop_classes(n, colouring, set(cols[:k]))
        s = summary(n, reduced)
        print(f"drop {k} classes of u=3: t={s['t']} "
              f"Var={float(s['var']):.4f} Var/24={float(s['var']) / 24:.5f} "
              f"lhs={s['lhs']:.4f} rhs={s['rhs']:.4f}")
    print("dropping both colours of one coordinate direction restores "
          "regularity (Var=0 at even k)")

    print("\n== Table 6: colour-set entropy (empirical t+Var/24 <= 2H+2) ==")
    cases = [("quotient u=2", antipodal_quotient(2)),
             ("quotient u=3", antipodal_quotient(3)),
             ("cube Q_5", cube(5)),
             ("cube Q_4", cube(4)),
             ("2 x quotient u=2",
              disjoint_union([antipodal_quotient(2)] * 2)),
             ("K4 copies N=12", k4_copies(12)),
             ("greedy N=24", (24, sequential_greedy(24, seed=3, tries=30)))]
    for label, (n, colouring) in cases:
        s = summary(n, colouring)
        print(f"{label:18s} N={n:3d} t={s['t']:3d} H={s['entropy']:6.3f} "
              f"2H+2={2 * s['entropy'] + 2:7.3f} lhs={s['lhs']:7.3f} "
              f"gap={2 * s['entropy'] + 2 - s['lhs']:6.3f}")

    print("\n== Table 7: rigidity / perturbations of the extremal graph ==")
    for u in (2, 3):
        n, colouring = antipodal_quotient(u)
        adjacent, nonadjacent = separating_colours(n, colouring)
        print(f"u={u}: non-edge colour-union sizes "
              f"{dict(sorted(nonedge_colour_unions(n, colouring).items()))} "
              f"of t={len(classes_of(colouring))}; separating colours "
              f"adjacent {dict(sorted(adjacent.items()))}, "
              f"non-adjacent {dict(sorted(nonadjacent.items()))}")
    n, colouring = antipodal_quotient(2)
    swaps = valid = 0
    for e1, e2 in combinations(sorted(colouring), 2):
        if colouring[e1] == colouring[e2]:
            continue
        swaps += 1
        swapped = dict(colouring)
        swapped[e1], swapped[e2] = colouring[e2], colouring[e1]
        if check_partition_bruteforce(n, swapped):
            valid += 1
    print(f"single colour swaps preserving the partition at u=2: "
          f"{valid}/{swaps}")

    print("\n== Table 8: structured constructions vs sequential greedy ==")
    for n in (8, 12, 16, 20, 24, 32, 48, 64, 96, 128, 256):
        if n in (16, 64, 256):
            u = {16: 2, 64: 3, 256: 4}[n]
            label, (nn, colouring) = f"quotient u={u}", antipodal_quotient(u)
        elif n in (8, 32, 128):
            d = int(math.log2(n))
            label, (nn, colouring) = f"cube Q_{d}", cube(d)
        elif n % 16 == 0:
            label = f"{n // 16} x quotient u=2"
            nn, colouring = disjoint_union(
                [antipodal_quotient(2)] * (n // 16))
        else:
            label, (nn, colouring) = "K4 copies", k4_copies(n)
        s = summary(nn, colouring)
        greedy = summary(n, sequential_greedy(n, seed=3, tries=30)) \
            if n <= 64 else None
        greedy_text = f"greedy t={greedy['t']}" if greedy else "greedy -"
        print(f"N={n:4d} {label:16s} t={s['t']:3d} rhs={s['rhs']:6.2f} "
              f"slack={s['rhs'] - s['lhs']:6.2f}   {greedy_text}")


if __name__ == "__main__":
    main()
