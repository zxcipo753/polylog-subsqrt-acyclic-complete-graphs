#!/usr/bin/env python3
"""Finite checks for acyclic edge colorings of complete and multipartite graphs.

Run with --output - for deterministic JSON. Python 3.8 or later, standard library.
"""
import argparse
import json
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import ceil, comb, factorial, gcd, isqrt, log, log2, prod
from pathlib import Path
from random import Random


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def next_prime(n):
    while not is_prime(n):
        n += 1
    return n


def cycles(step):
    """Cycles of a partial injection. A missing successor is encoded by -1."""
    seen = [-1] * len(step)
    for start in range(len(step)):
        u = start
        while u >= 0 and seen[u] < 0:
            seen[u] = start
            u = step[u]
        if u >= 0 and seen[u] == start:
            component = [u]
            u = step[u]
            while u != component[0]:
                component.append(u)
                u = step[u]
            yield component


def winding_checks():
    """Compare the switches on slots with independent walks on the enlarged graph."""
    primes = [p for p in range(5, 74) if is_prime(p)]
    counts = Counter()
    for p in primes:
        slopes = [2] if p > 23 else list(range(1, min(6, p - 2) + 1))
        for slope in slopes:
            winding = slope + 1
            even_slope = slope % 2 == 0
            scale = winding if even_slope else winding // 2
            period = 2 * p if even_slope else p
            projection = [z * scale % period for z in range(2 * p)]
            for diff in range(1, p):
                inverse = pow(diff, -1, p)
                row_slot = [2 * (x * inverse % p) for x in range(p)]
                col_slot = [(row_slot[(diff - y) % p] - 1) % (2 * p) for y in range(p)]
                forward = [(-x) % p for x in range(p)] + [-1] * p
                back = [(diff - y) % p for y in range(p)] + [-1] * p
                successor = [(z + 1) % (2 * p) for z in range(2 * p)]
                cuts = []
                for k in range(p - 1):
                    u = -k * pow(winding, -1, p) % p
                    x = (diff - k) * pow(winding, -1, p) % p
                    v, y = (-u) % p, (diff - x) % p
                    assert (slope * u + k) % p == v and (slope * x + k) % p == y
                    forward[u], forward[p + k] = p + k, v
                    back[y], back[p + k] = p + k, x
                    a, b = row_slot[u], col_slot[y]
                    cuts.append((a, b))
                    successor[a], successor[b] = successor[b], successor[a]
                    r = k + 1
                    if r < 2:
                        continue
                    # Suppress just the new vertices along directed graph walks.
                    for old in range(p):
                        col, row = forward[old], back[old]
                        through_row = col_slot[col] if col < p else row_slot[back[col]]
                        through_col = row_slot[row] if row < p else col_slot[forward[row]]
                        assert successor[row_slot[old]] == through_row
                        assert successor[col_slot[old]] == through_col
                    if slope == 2:
                        boundary = [0, r - 1] if r % 2 == 0 else [0, 1, r - 1]
                    else:
                        boundary = sorted(set(range(min(r, winding))) |
                                          set(range(max(0, r - winding), r)))
                    marked = {z for i in boundary for z in cuts[i]}
                    increments = [(projection[y] - projection[z]) % period
                                  for z, y in enumerate(successor)]
                    allowed = {2, winding, 2 * slope} if even_slope else {1, scale, slope}
                    assert set(increments) <= allowed
                    turns = []
                    for cycle in cycles(successor):
                        assert not marked.isdisjoint(cycle)
                        displacement = sum(increments[z] for z in cycle)
                        assert displacement > 0 and displacement % period == 0
                        turns.append(displacement // period)
                    assert sum(turns) == winding
                    if slope == 2 and r % 2:
                        assert sorted(turns) == [1, 2]
                    counts["slope_two" if slope == 2 else "other_slopes"] += 1
    return {"slope_two_prime_interval_pairs": sum(p - 2 for p in primes),
            "slope_two_prime_interval_pairs_through_p_minus_two": sum(p - 3 for p in primes),
            "slope_two_color_difference_cases": counts["slope_two"],
            "other_slope_color_difference_cases": counts["other_slopes"],
            "slope_two_primes": primes, "other_slopes_through_prime": 23}


def exterior(p, r):
    """Induce each permutation on the interval, then delete both endpoint pairs."""
    maps, multiplicity = [], Counter()
    longest = 0
    inv_two = (p + 1) // 2
    for label in range(r):
        image = []
        total_time = 0
        for start in range(r):
            x, elapsed = start, 0
            while True:
                x = ((3 * label - x) * inv_two) % p
                elapsed += 1
                if x < r:
                    break
                assert elapsed < p
            end = x
            for i in range(1, elapsed + 1):
                x = (3 * label - 2 * x) % p
                assert (x < r) == (i == elapsed)
            assert x == start
            image.append(end)
            total_time += elapsed
            longest = max(longest, elapsed)
            if 0 < start < r - 1 and 0 < end < r - 1:
                multiplicity[start - 1, end - 1] += 1
                # Test the possible next row for a reused affine corner label.
                next_row = (3 * label - 2 * end - 1) % p
                if 0 < next_row < r - 1:
                    assert elapsed == 1 and next_row == start - 1
        assert sorted(image) == list(range(r))
        assert total_time == p      # every orbit meets the interval in these examples
        maps.append([y - 1 if 0 < y < r - 1 else -1 for y in image[1:-1]])
    return maps, multiplicity, longest


def return_checks():
    count = largest_time = largest_multiplicity = 0
    for p in range(17, 128):
        if not is_prime(p):
            continue
        for d in range(1, (p - 1) // 16 + 1, 2):
            r = p - d
            _, mult, time = exterior(p, r)
            limit = 2 if d == 1 else 2 + (d - 1).bit_length()
            assert time <= limit and (1 << limit) + 1 < p
            assert max(mult.values()) <= time
            assert all(mult[x, x] == 1 for x in range(r - 2))
            largest_time = max(largest_time, time)
            largest_multiplicity = max(largest_multiplicity, max(mult.values()))
            count += 1
    assert count == 52
    return {"dense_prime_interval_pairs": count, "maximum_return": largest_time,
            "maximum_interior_multiplicity": largest_multiplicity}


def path_closure_checks():
    m = 4
    full = list(permutations(range(m)))
    partial = {tuple(y if mask & (1 << x) else -1 for x, y in enumerate(pi))
               for pi in full for mask in range(1 << m)}

    def root_length(pi, ext):
        inverse = {y: x for x, y in enumerate(pi) if y >= 0}
        x = 0
        for length in range(1, m + 1):
            x = inverse.get(ext[x], -1)
            if x < 0:
                return 0
            if x == 0:
                return length
        raise AssertionError("a path failed to terminate")

    count = 0
    for shown in sorted(partial):
        if shown[0] != 0:
            continue
        s = sum(y >= 0 for y in shown)
        completions = [pi for pi in full if all(y < 0 or y == pi[x]
                                                for x, y in enumerate(shown))]
        for ext in partial:
            if root_length(shown, ext):
                assert ext[0] in shown
                continue
            lengths = [root_length(pi, ext) for pi in completions]
            for limit in range(1, m - s + 1):
                closed = sum(0 < length <= limit for length in lengths)
                assert closed * (m - s - limit + 1) <= limit * len(completions)
                count += 1
    assert count == 6375
    return count


def moment_checks():
    for m in range(1, 8):
        total = sum(2 ** sum(1 for _ in cycles(pi)) for pi in permutations(range(m)))
        assert total == (m + 1) * factorial(m)
    histograms = 0
    for bins in range(1, 6):
        denominator = 1 << bins
        for t in range(1, 9):
            for dividers in combinations(range(t + bins - 1), bins - 1):
                cuts = (-1,) + dividers + (t + bins - 1,)
                ns = [b - a - 1 for a, b in zip(cuts, cuts[1:])]
                factors = []
                for b, n in enumerate(ns):
                    numerator = sum(ns[a] * (denominator >> (b - a)) for a in range(b))
                    ceiling = (numerator + denominator - 1) // denominator
                    factors.append(comb(n + ceiling, n))
                assert prod(factors) <= 8 ** t
                histograms += 1
    q = 6
    weights = [[(i + 2 * j) % 5 for j in range(q)] for i in range(q)]
    for k in range(1, 5):
        actual = sum(prod(weights[i][pi[i]] for i in range(k)) for pi in permutations(range(q)))
        injected = sum(prod(weights[i][labels[i]] for i in range(k))
                       for labels in permutations(range(q), k))
        assert actual == factorial(q - k) * injected
        assert injected <= prod(sum(row) for row in weights[:k])
    return {"permutations_through_order_seven": sum(factorial(n) for n in range(1, 8)),
            "bin_histograms": histograms, "distinct_source_moment_orders": [1, 2, 3, 4]}


def trace_checks():
    """Compare two closing orders with all ordered simple cycles, including overlaps."""
    m, q = 6, 7
    colors = [[(x + 2 * y) % q for y in range(m)] for x in range(m)]
    retained = {0, 1}
    hits = {(x, y) for x in range(m) for y in range(m) if colors[x][y] not in retained}
    count = Counter()

    def sources(edges):
        return {colors[x][y] for x, y in edges}

    for anchor in sorted(hits):
        u, v = anchor
        for j in (2, 3, 4):
            actual = set()
            for rows in permutations([i for i in range(m) if i != u], j - 1):
                for cols in permutations([i for i in range(m) if i != v], j - 1):
                    edges = (anchor,) + tuple(zip(rows, cols))
                    cross = {colors[edges[(i + 1) % j][0]][edges[i][1]] for i in range(j)}
                    if len(cross) == 1 and cross <= retained and set(edges) <= hits:
                        if len(sources(edges)) == j:
                            actual.add(edges)
                        else:
                            count["repeated_source_cycles_excluded"] += 1
            histories = {frozenset(sources(cycle)) for cycle in actual}
            histories.add(frozenset(sources([anchor])))
            for past in histories:
                found = set()

                def extend(c, closing, edges):
                    x = next((i for i in range(m) if colors[i][edges[-1][1]] == c), -1)
                    if x < 0 or any(i == x for i, _ in edges):
                        return
                    if len(edges) == j - 1:
                        y = next((i for i in range(m) if colors[u][i] == c), -1)
                        if (x, y) not in hits or any(i == y for _, i in edges):
                            return
                        if colors[x][y] in sources(edges):
                            return
                        if closing is None:
                            if colors[x][y] in past:
                                return
                            count["unexposed_closings"] += 1
                        else:
                            if (x, y) != closing:
                                return
                            count["known_closings"] += 1
                        cycle = edges + ((x, y),)
                        assert cycle not in found
                        found.add(cycle)
                        return
                    for y in range(m):
                        if ((x, y) in hits and colors[x][y] not in sources(edges)
                                and all(i != y for _, i in edges)):
                            extend(c, closing, edges + ((x, y),))

                for c in retained:
                    extend(c, None, (anchor,))
                for x, y in hits:
                    if colors[x][y] in past and colors[u][y] in retained:
                        extend(colors[u][y], (x, y), (anchor,))
                assert found == actual
                count["histories"] += 1
                count["shared_nonanchor_sources"] += sum(
                    bool((sources(cycle) & past) - sources([anchor])) for cycle in actual)
    assert (count["histories"], count["known_closings"], count["unexposed_closings"],
            count["repeated_source_cycles_excluded"]) == (140, 76, 92, 160)
    assert count["shared_nonanchor_sources"] > 0
    return dict(count)


class ColoredGraph:
    """Store actual edges. Audit each pair by accounting for every edge in its paths."""

    def __init__(self, order):
        self.order = order
        self.neighbors = [0] * order
        self.mates = {}
        self.sizes = Counter()

    def add(self, x, y, c):
        assert x != y and not (self.neighbors[x] & (1 << y))
        self.neighbors[x] |= 1 << y
        self.neighbors[y] |= 1 << x
        if c not in self.mates:
            self.mates[c] = [-1] * self.order
        mate = self.mates[c]
        assert mate[x] < 0 and mate[y] < 0
        mate[x], mate[y] = y, x
        self.sizes[c] += 1

    def audit(self, degree):
        assert all(bin(row).count("1") == degree for row in self.neighbors)
        assert 2 * sum(self.sizes.values()) == degree * self.order
        data = []
        for c, mate in sorted(self.mates.items()):
            support = sum(1 << i for i, y in enumerate(mate) if y >= 0)
            data.append((mate, support, self.sizes[c]))
        for (left, support_a, size_a), (right, support_b, size_b) in combinations(data, 2):
            endpoints = support_a ^ support_b
            remaining = size_a + size_b
            while endpoints:
                first_bit = endpoints & -endpoints
                u = first_bit.bit_length() - 1
                endpoints ^= first_bit
                a, b = (left, right) if left[u] >= 0 else (right, left)
                while True:
                    v = a[u]
                    remaining -= 1
                    u = b[v]
                    if u < 0:
                        end = v
                        break
                    remaining -= 1
                    if a[u] < 0:
                        end = u
                        break
                last_bit = 1 << end
                assert endpoints & last_bit
                endpoints ^= last_bit
            assert remaining == 0, "a two-color component without endpoints survives"
        return {"vertices": self.order, "degree": degree, "edges": sum(self.sizes.values()),
                "colors_used": len(data), "color_pairs": comb(len(data), 2)}


def audit_square(square):
    """Independent directed-path count for a square of actual edge colors."""
    n = len(square)
    assert all(len(row) == n for row in square)
    colors = sorted(set().union(*map(set, square)))
    left = {c: [-1] * n for c in colors}
    right = {c: [-1] * n for c in colors}
    for x, row in enumerate(square):
        for y, c in enumerate(row):
            assert c >= 0 and left[c][x] < 0 and right[c][y] < 0
            left[c][x], right[c][y] = y, x
    for a, b in combinations(colors, 2):
        reverse = right[b]
        step = [reverse[y] if y >= 0 else -1 for y in left[a]]
        # A path starts at a row with no predecessor. Isolated rows count too.
        starts = [True] * n
        for u in step:
            if u >= 0:
                starts[u] = False
        visited = 0
        for u, start in enumerate(starts):
            if start:
                while u >= 0:
                    visited += 1
                    u = step[u]
        assert visited == n, (a, b)
    return {"vertices_per_side": n, "edges": n * n, "colors_used": len(colors),
            "color_pairs": comb(len(colors), 2)}


def fresh_extension(color, labels, hits):
    """Construct an example by testing fresh colors against actual alternating paths."""
    m, q = len(color), len(labels)
    fixed = [[labels[c] for c in row] for row in color]
    left, right = [dict() for _ in range(m)], [dict() for _ in range(m)]
    for x in range(m):
        for y, c in enumerate(fixed[x]):
            if (x, y) not in hits:
                left[x][c], right[y][c] = y, x
    source_colors = [set() for _ in range(q)]
    for x, y in sorted(hits):
        source = color[x][y]
        fresh = q
        while True:
            blocked = fresh in source_colors[source] or fresh in left[x] or fresh in right[y]
            if not blocked:
                for other in left[x].keys() & right[y].keys():
                    u = x
                    while other in left[u]:
                        v = left[u][other]
                        if v == y:
                            blocked = True
                            break
                        if fresh not in right[v]:
                            break
                        u = right[v][fresh]
                    if blocked:
                        break
            if not blocked:
                break
            fresh += 1
        fixed[x][y] = fresh
        source_colors[source].add(fresh)
        left[x][fresh], right[y][fresh] = y, x
    for c in range(q):
        assert len(source_colors[c]) == sum(color[x][y] == c for x, y in hits)
    return fixed


def prolong(p, r, corner):
    """Build the entire square after deleting old zeros and new endpoint pairs."""
    m, n = r - 2, p + r - 3
    square = [[-1] * n for _ in range(n)]
    for a in range(1, p):
        for b in range(1, p):
            k = (b - 2 * a) % p
            square[a - 1][b - 1] = p + k if k < r else (a + b) % p
        for j in range(1, r - 1):
            square[a - 1][p - 2 + j] = (3 * a + j) % p
    for k in range(1, r - 1):
        for b in range(1, p):
            square[p - 2 + k][b - 1] = (b + (b - k) * ((p + 1) // 2)) % p
        square[p - 2 + k][p - 1:] = [p + c for c in corner[k - 1]]
    assert len(corner) == m and len(square[-1]) == n
    return square


def chosen_corner(p, r, seed, base=None, padded=None, grid=False):
    maps, mult, _ = exterior(p, r)
    m, rng = r - 2, Random(seed)
    if base is None:
        q = next_prime(r)
        base = [[(u + 2 * v) % q for v in range(1, m + 1)] for u in range(1, m + 1)]
    else:
        assert len(base) == m and all(len(row) == m for row in base)
        symbols = sorted(set().union(*map(set, base)))
        number = {c: i for i, c in enumerate(symbols)}
        base = [[number[c] for c in row] for row in base]
        q = max(r, len(symbols))
    if padded is not None:
        assert padded >= q
        q = padded
    assert r <= q <= 2 * m
    rows, cols = list(range(m)), list(range(m))
    if not grid:
        rng.shuffle(rows)
        rng.shuffle(cols)
    color = [[base[u][v] for v in cols] for u in rows]
    labels = list(range(q))
    rng.shuffle(labels)
    if grid:
        for source in range(9, 46, 3):
            old = labels.index(source // 3)
            labels[source], labels[old] = labels[old], labels[source]
        old = labels.index(r)
        labels[11], labels[old] = labels[old], labels[11]

    left, right = [[-1] * m for _ in range(q)], [[-1] * m for _ in range(q)]
    for x, row in enumerate(color):
        for y, c in enumerate(row):
            assert left[c][x] == right[c][y] == -1
            left[c][x], right[c][y] = y, x
    denominator = 1
    for i in range(2, m + 1):
        denominator *= i // gcd(i, denominator)
    hits = set()
    largest_mass = largest_overlay = selected_cycles = 0
    for c in range(q):
        mass = [0] * m
        class_cycles = 0
        for label, ext in enumerate(maps):
            step = [right[c][y] if y >= 0 else -1 for y in ext]
            count = 0
            for cycle in cycles(step):
                count += 1
                for x in cycle:
                    mass[x] += denominator // len(cycle)
                if labels[c] == label:
                    x = rng.choice(cycle)
                    hits.add((x, left[c][x]))
                    selected_cycles += 1
            largest_overlay = max(largest_overlay, count)
            class_cycles += count
        assert sum(mass) == denominator * class_cycles
        assert all(mass[x] >= mult[x, y] * denominator for x, y in enumerate(left[c]) if y >= 0)
        largest_mass = max(largest_mass, max(mass))
    assert len(hits) == selected_cycles
    assert largest_overlay <= ceil(8 * log2(2 * m))
    assert largest_mass <= denominator * 1300 * max(mult.values()) * ceil(8 * log(m))
    assert max(Counter(color[x][y] for x, y in hits).values()) <= largest_overlay
    degrees = Counter(("row", x) for x, y in hits)
    degrees.update(("column", y) for x, y in hits)
    max_rectangles = 0
    for x, y in hits:
        rectangles = 0
        for c in range(q):
            other_y, other_x = left[c][x], right[c][y]
            if (other_x, other_y) not in hits or other_x == x or other_y == y:
                continue
            assert color[other_x][other_y] != color[x][y]
            rectangles += (other_x, y) not in hits and (x, other_y) not in hits
        max_rectangles = max(max_rectangles, rectangles)
    stats = {"overlays": q * r, "largest_overlay": largest_overlay, "hits": len(hits),
             "maximum_hit_degree": max(degrees.values()), "maximum_mixed_rectangles": max_rectangles,
             "maximum_sum_of_root_probabilities": str(Fraction(largest_mass, denominator))}
    if grid:
        cells = {(x - 1, y - 1) for x in range(3, 16, 3) for y in range(3, 16, 3)}
        for x, y in cells:
            assert maps[labels[color[x][y]]][x] == y and (x, y) in hits
        witness = [(5, 5), (1, 5), (1, 4), (3, 4), (3, 3), (5, 3)]
        source = []
        for i, (u, v) in enumerate(witness):
            x, y = u - 1, v - 1
            if i % 2 == 0:
                assert maps[labels[color[x][y]]][x] == y and (x, y) in hits
                source.append(color[x][y])
            else:
                assert (x, y) not in hits and color[x][y] == 11 and labels[11] >= r
        assert source == [15, 9, 9]
        assert len({color[x][y] for x, y in cells}) == 13
        stats.update({"forced_grid_cells": len(cells), "prescribed_source_labels": 13,
                      "six_cycle_hit_sources": source})
        return None, stats
    return fresh_extension(color, labels, hits), stats


def recursive_examples():
    graphs, overlays = {}, {}
    inner = None
    for p, r, seed in [(53, 50, 20261210), (101, 96, 20261210), (107, 102, 37),
                       (17, 16, 37)]:
        corner, stats = chosen_corner(p, r, seed, base=inner if p == 107 else None,
                                      padded=28 if p == 17 else None)
        square = prolong(p, r, corner)
        n = len(square)
        graphs[str(n)] = audit_square(square)
        overlays[str(n)] = stats
        if p == 53:
            inner = square
        if p == 107:
            assert n == 206 and len(inner) == 100
            graphs["205"] = audit_square([row[1:] for row in square[:-1]])
    _, diagnostic = chosen_corner(101, 50, 1729, grid=True)
    p, r = 29, 28
    affine = [[(u + 2 * v + 1) * pow(3, -1, p) % p for v in range(1, r - 1)]
              for u in range(1, r - 1)]
    near_full = audit_square(prolong(p, r, affine))
    assert near_full["colors_used"] <= near_full["vertices_per_side"] + 3 + p - r
    assert set(graphs) == {"100", "194", "205", "206", "30"}
    nested = {}
    for inner_p, inner_r, outer_p, outer_r in [(29, 22, 53, 50), (53, 44, 101, 96)]:
        corner, _ = chosen_corner(inner_p, inner_r, 1729)
        inside = prolong(inner_p, inner_r, corner)
        inner_result = audit_square(inside)
        assert len(inside) == outer_r - 2
        corner, _ = chosen_corner(outer_p, outer_r, 37, base=inside)
        outside = prolong(outer_p, outer_r, corner)
        nested[str(len(outside))] = {"inner": inner_result, "outer": audit_square(outside)}
    return {"graphs": graphs, "corner_overlay_statistics": overlays, "affine_corner": near_full,
            "additional_two_level_graphs": nested, "grid_and_six_cycle": diagnostic}


def prime_powers(k):
    factors = []
    d = 2
    while d * d <= k:
        if k % d == 0:
            power = 1
            while k % d == 0:
                power *= d
                k //= d
            factors.append((d, power))
        d += 1
    if k > 1:
        factors.append((k, k))
    return factors


def weights(k, p):
    values = []
    for i in range(k):
        value = 1
        for prime, power in prime_powers(k):
            stride = power // prime
            representative = (i + stride // 2) % stride - stride // 2
            if (i - representative) % power == 0:
                value *= 1 - prime
        values.append(value % p)
    assert all(values)
    if k % 2:
        assert all(values[i] == values[-i] for i in range(k))
    for stride in range(1, k):
        if k % stride == 0:
            assert all(sum(values[a::stride]) % p == 0 for a in range(stride))
    return values


def bipartite_block(k, p):
    w = weights(k, p)
    vertices = [(i, x) for i in range(k) for x in range(1, p)]
    square = []
    for i, x in vertices:
        row = []
        for j, y in vertices:
            r = (j - i) % k
            c = (y - x - r) * pow(w[i], -1, p) % p
            row.append(r * p + c)
        square.append(row)
    result = audit_square(square)
    assert result["colors_used"] <= k * p
    return result


def clique_block(k, p):
    w = weights(k, p)
    inv_two = (k + 1) // 2
    vertices = [(i, x) for i in range(k) for x in range(1, p)]
    graph = ColoredGraph(len(vertices))
    for a, (i, x) in enumerate(vertices):
        for b in range(a):
            j, y = vertices[b]
            r = (i + j) * inv_two % k
            c = (x + y - r) * pow(w[(i - r) % k], -1, p) % p
            assert (x + y - r - w[(j - r) % k] * c) % p == 0
            graph.add(a, b, r * p + c)
    result = graph.audit(len(vertices) - 1)
    assert result["colors_used"] <= k * p
    return result


def base_factors(s, p):
    w = weights(s, p)
    partners, edge_weights = [], []
    for r in range(s):
        partner = [(2 * r - i) % s for i in range(s)] + [r]
        partner[r] = s
        values = [w[(i - r) % s] for i in range(s)] + [0]
        values[s] = values[r] = w[0] * pow(2, -1, p) % p
        assert all(partner[partner[i]] == i and values[i] == values[partner[i]]
                   for i in range(s + 1))
        partners.append(partner)
        edge_weights.append(values)
    for r, v in combinations(range(s), 2):
        steps = [partners[v][partners[r][i]] for i in range(s + 1)]
        for orbit in cycles(steps):
            assert sum(edge_weights[r][i] for i in orbit) % p == 0
            assert sum(edge_weights[v][partners[r][i]] for i in orbit) % p == 0
    return partners, edge_weights


def multipartite_block(t, k, p):
    s, size = 2 * t - 1, k * (p - 1)
    assert gcd(k, factorial(2 * t)) == 1 and p > 2 * t * k
    partners, base_weights = base_factors(s, p)
    fiber = weights(k, p)
    graph = ColoredGraph((s + 1) * size)
    for r in range(1, s):  # the endpoints of each omitted factor-zero edge form one part
        for i, j in enumerate(partners[r]):
            if i > j:
                continue
            for b in range(k):
                for d in range(k):
                    h = (b + d) % k
                    label = (r - 1) * k + h
                    w = base_weights[r][i] * fiber[(b - h * ((k + 1) // 2)) % k]
                    assert (w - base_weights[r][j] * fiber[(d - h * ((k + 1) // 2)) % k]) % p == 0
                    inverse = pow(w, -1, p)
                    for x in range(1, p):
                        u = (i * k + b) * (p - 1) + x - 1
                        for y in range(1, p):
                            v = (j * k + d) * (p - 1) + y - 1
                            c = (x + y - label) * inverse % p
                            graph.add(u, v, label * p + c)
    full = (1 << graph.order) - 1
    block = (1 << size) - 1
    for i, j in enumerate(partners[0]):
        outside_part = full ^ ((block << (i * size)) | (block << (j * size)))
        assert all(neighbors == outside_part for neighbors in graph.neighbors[i * size:(i + 1) * size])
    result = graph.audit((s - 1) * size)
    assert result["colors_used"] <= (s - 1) * k * p
    return result


def refined_factor_orbits(t, k, p):
    """Check the two weight sums separately along each actual two-step orbit."""
    s = 2 * t - 1
    partners, base_weights = base_factors(s, p)
    fiber_weights = weights(k, p)
    factors = []
    for r in range(s):
        for h in range(k):
            partner, weight = [], []
            for i in range(s + 1):
                for b in range(k):
                    partner.append(partners[r][i] * k + (h - b) % k)
                    weight.append(base_weights[r][i] * fiber_weights[(b - h * ((k + 1) // 2)) % k] % p)
            assert all(partner[y] == x and weight[x] == weight[y] for x, y in enumerate(partner))
            factors.append((partner, weight))
    orbits = 0
    for (left, first), (right, second) in combinations(factors, 2):
        for orbit in cycles([right[y] for y in left]):
            assert len(orbit) < p
            assert sum(first[x] for x in orbit) % p == 0
            assert sum(second[left[x]] for x in orbit) % p == 0
            orbits += 1
    return orbits


def block_checks():
    for k in range(1, 33):
        weights(k, 101)
    for s in (3, 5, 9, 15):
        base_factors(s, 101)
    return {
        "bipartite": {str(k * (p - 1)): bipartite_block(k, p)
                      for k, p in ((1, 2), (2, 5), (4, 7), (6, 11), (9, 11))},
        "complete": {str(k * (p - 1)): clique_block(k, p)
                     for k, p in ((1, 3), (3, 5), (5, 7), (9, 11), (15, 17))},
        "balanced_multipartite": {"{}x{}".format(t, 2 * k * (p - 1)): multipartite_block(t, k, p)
                                  for t, k, p in ((3, 1, 7), (3, 1, 11), (2, 1, 37), (2, 5, 23))},
        "cyclic_weight_orders_tested": 32,
        "factorizations_tested_in_full": [4, 6, 10, 16],
        "refined_orbits_at_prime_1009": {"t={},k={}".format(t, k): refined_factor_orbits(t, k, 1009)
                                          for t, k in ((2, 5), (3, 7), (4, 11), (5, 11), (6, 13))}}


def sieve_checks():
    a = Fraction(117, 250)
    intervals = [(a, Fraction(1, 2), Fraction(133, 1000)),
                 (Fraction(1, 2), 1 - a, Fraction(9, 80))]
    integral = upper_sum = 0
    levels = []
    for u, v, delta in intervals:
        errors = [v / 2 + delta, (3 * v - 1 + 3 * delta) / 2, Fraction(1, 3) + delta]
        assert max(errors) < a and 1 - v > delta / 2
        levels.append({"interval": [str(u), str(v)], "level": str(delta),
                       "error_exponents": [str(e) for e in errors]})
        integral += (v - u) * (2 - u - v) / delta
        width = (v - u) / 4
        upper_sum += sum(2 * width * (1 - u - j * width) / delta for j in range(4))
    assert integral == Fraction(1958752, 3740625) < upper_sum < 1 - a
    assert 1 - 2 * a < a and 3 * a > 1

    for R in (2, 7, 16, 31):
        indices = [n for n in range(1, R + 1) if all(q == power for q, power in prime_powers(n))]
        mu = {i: (-1) ** len(prime_powers(i)) for i in indices}
        phi = {i: prod(q - 1 for q, _ in prime_powers(i)) for i in indices}
        G = sum(Fraction(1, phi[i]) for i in indices)
        assert G >= sum(Fraction(1, n) for n in range(1, R + 1))
        coeff = {i: Fraction(i * mu[i], phi[i]) / G *
                 sum(Fraction(1, phi[d]) for d in indices if i * d <= R and gcd(i, d) == 1)
                 for i in indices}
        assert coeff[1] == 1 and all(abs(c) <= 1 for c in coeff.values())
        for d in indices:
            assert sum(coeff[i] / i for i in indices if i % d == 0) == Fraction(mu[d], phi[d]) / G
        mass = sum(coeff[i] * coeff[j] * gcd(i, j) / (i * j) for i in indices for j in indices)
        assert mass == 1 / G
        for n in range(R + 1, 3 * R + 1):
            assert sum(coeff[i] for i in indices if n % i == 0) ** 2 >= int(is_prime(n))
    return {"exponent": str(a), "levels": levels, "integral": str(integral),
            "four_bins_per_level_upper_sum": str(upper_sum), "available_mass": str(1 - a),
            "selberg_radii": [2, 7, 16, 31]}


def fresh_counting_checks():
    ratio = Fraction(1, 2)
    mixed = 1 / (1 - ratio)
    fresh = ratio / (1 - ratio ** 2)
    assert 8 - (3 + mixed + fresh) > 2
    reconstructions = 0
    for j in range(2, 9):
        for root in range(2 * j):
            for a, b in permutations(range(4), 2):
                cycle = [a if (i - root) % 2 == 0 else b for i in range(2 * j)]
                kept = [cycle[(root + k) % (2 * j)] for k in (1, 2)]
                assert cycle == [kept[(i - root - 1) % 2] for i in range(2 * j)]
                assert all(cycle[i] == cycle[(root + 2) % (2 * j)]
                           for i in range(root % 2, 2 * j, 2))
                reconstructions += 1
    return {"reconstructed_alternations": reconstructions, "rejections_per_degree": str(3 + mixed + fresh),
            "fresh_colors_per_degree": 8}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="-", help="JSON destination, or - for standard output")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run with Python assertions enabled")
    result = {"winding": winding_checks(), "first_returns": return_checks(),
              "conditional_path_inequalities": path_closure_checks(), "moments": moment_checks(),
              "overlapping_traces": trace_checks(), "fresh_color_counting": fresh_counting_checks(),
              "prolongations": recursive_examples(), "weighted_blocks": block_checks(),
              "sieve": sieve_checks()}
    output = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.output == "-":
        sys.stdout.write(output)
    else:
        Path(args.output).write_text(output, encoding="utf-8")


if __name__ == "__main__":
    main()
