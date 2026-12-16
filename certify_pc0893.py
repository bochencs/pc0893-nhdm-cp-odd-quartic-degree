"""Offline integer checks for the simple-spectrum NHDM degree theorem.

Requires Python >= 3.9, NumPy, SymPy and enabled assertions."""

from collections import defaultdict
from itertools import combinations, combinations_with_replacement, islice, permutations, product
from math import comb, gcd

import numpy as np
import sympy as sp


def weights(size):
    pairs = list(combinations_with_replacement(range(size), 2))
    rows = set()
    for left, right in combinations(pairs, 2):
        row = tuple(left.count(index) - right.count(index) for index in range(size))
        rows.add(max(row, tuple(-entry for entry in row)))
    return sorted(rows)


def determinants(block):
    rank = block.shape[-1]
    result = np.zeros(block.shape[0], dtype=np.int64)
    for perm in permutations(range(rank)):
        inversions = sum(first > second for first, second in combinations(perm, 2))
        term = (-1) ** inversions
        for index, column in enumerate(perm):
            term = term * block[:, index, column]
        result += term
    return result


def enumerate_maximum(size):
    assert 2 <= size <= 5
    rows = weights(size)
    matrix = np.array(rows, dtype=np.int64)[:, :-1]
    representatives = {}
    for index, row in enumerate(rows):
        shape = min(tuple(sorted(row)), tuple(sorted(-entry for entry in row)))
        representatives[shape] = index
    best = 0
    checked = 0
    for anchor in representatives.values():
        others = sorted(set(range(len(rows))) - {anchor})
        choices = combinations(others, size - 1)
        while batch := list(islice(choices, 32768)):
            checked += len(batch)
            indices = np.column_stack((np.full(len(batch), anchor), batch))
            block = matrix[indices]
            minors = np.column_stack([
                (-1) ** index * determinants(np.delete(block, index, axis=1))
                for index in range(size)
            ])
            assert np.abs(minors).max() <= 2 ** (size - 1)
            assert not np.any((minors[:, :, None] * block).sum(axis=1))
            divisor = np.maximum(1, np.gcd.reduce(np.abs(minors), axis=1))
            degrees = np.abs(minors).sum(axis=1) // divisor
            winner = degrees.argmax()
            if degrees[winner] > best:
                best = int(degrees[winner])
                witness = [rows[index] for index in indices[winner]]
                relation = (minors[winner] // divisor[winner]).tolist()
    assert checked == len(representatives) * comb(len(rows) - 1, size - 1)
    assert best > (size - 1) * 2 ** (size - 2)
    assert sp.Matrix(witness).rank() == size - 1
    assert sp.Matrix([relation]) * sp.Matrix(witness) == sp.zeros(1, size)
    assert gcd(*relation) == 1 and sum(map(abs, relation)) == best
    print(f"N={size}: {len(rows)} weights, {checked:,} visits, D={best}")
    return best


def check_family(size):
    basis = sp.eye(size)
    rows = sp.Matrix.vstack(*[
        2 * basis[index, :] - basis[(index + 1) % size, :]
        - basis[(index + 2) % size if index else 1, :]
        for index in range(size)
    ])
    coefficients = [(2 ** size - (-1) ** size) // 3] + [
        (2 ** size + (-1) ** (index - 1) * 2 ** (size - index)) // 3
        for index in range(1, size)
    ]
    assert sp.Matrix([coefficients]) * rows == sp.zeros(1, size)
    assert gcd(*coefficients) == 1 and min(coefficients) > 0
    assert abs(rows.minor_submatrix(1, 1).det(method='domain-ge')) == coefficients[1]
    assert 9 * sum(coefficients) == (3 * size + 1) * 2 ** size - (-1) ** size
    assert sp.im(sp.I ** coefficients[0]) != 0


def signed_blocks(rows, cutoff):
    def extend(index, remaining, charge, powers):
        if index == len(rows):
            yield charge, powers, cutoff - remaining
            return
        for power in range(-remaining, remaining + 1):
            total = tuple(old + power * entry for old, entry in zip(charge, rows[index]))
            yield from extend(index + 1, remaining - abs(power), total, powers + (power,))

    yield from extend(0, cutoff, (0,) * len(rows[0]), ())


def check_witness(size, cutoff, expected_count):
    labels = range(size)
    bilinears = [[(1, 0), (1, 0)]] + [
        [((index + step) % size, index) for step in (1, 2)] for index in range(1, size)
    ]
    rows = [tuple(sum(int(right == label) - int(left == label) for left, right in term)
                  for label in labels) for term in bilinears]
    independent = set()
    for first, second, third, fourth in product(labels, repeat=4):
        vector = tuple((second, fourth).count(label) - (first, third).count(label)
                       for label in labels)
        if any(vector):
            independent.add(min(vector, tuple(-entry for entry in vector)))
    assert len(independent) == {3: 9, 4: 27, 5: 65}[size]
    split = size // 2
    lookup = defaultdict(list)
    for charge, powers, cost in signed_blocks(rows[:split], cutoff):
        lookup[charge].append((powers, cost))
    below = nonreal = 0
    boundary = {}
    for charge, tail, cost in signed_blocks(rows[split:], cutoff):
        for head, spent in lookup.get(tuple(-entry for entry in charge), ()):
            minimum = cost + spent
            if minimum > cutoff:
                continue
            net = head + tail
            for extra in range((cutoff - minimum) // 2 + 1):
                for pairs in combinations_with_replacement(labels, extra):
                    positive = tuple(max(power, 0) + pairs.count(index)
                                     for index, power in enumerate(net))
                    negative = tuple(count - power for count, power in zip(positive, net))
                    degree = sum(positive) + sum(negative)
                    imaginary = (0, 1, 0, -1)[(positive[0] - negative[0]) % 4]
                    if degree < cutoff:
                        below += 1
                        nonreal += int(imaginary != 0)
                    else:
                        assert degree == cutoff and imaginary != 0
                        assert (positive, negative) not in boundary
                        boundary[positive, negative] = imaginary
    assert below == expected_count == comb(cutoff // 2 + size, size)
    assert nonreal == 0 and len(boundary) == 2
    positive, negative = max(boundary)
    assert min(positive) > 0 and not any(negative)
    phase = boundary[positive, negative]
    assert boundary[negative, positive] == -phase
    print(f"N={size}: {below:,} balanced below {cutoff}, {nonreal} nonreal; "
          f"first at {cutoff}: {positive}, Im={phase:+d}, conjugate Im={-phase:+d}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required: disable Python optimization")
    for size, expected in enumerate((3, 9, 23, 57), start=2):
        assert enumerate_maximum(size) == expected
    for size in range(3, 33):
        check_family(size)
    print("Symbolic family checks: N=3 through 32")
    for case in ((3, 9, 35), (4, 23, 1365), (5, 57, 237336)):
        check_witness(*case)
    print("PASS: all finite checks")
