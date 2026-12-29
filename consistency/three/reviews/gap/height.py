"""Uniform stopped height. Use fixed physical coordinates and ignore word restrictions."""
from collections import Counter
from itertools import product

ORDERS = ("05342", "03542", "30542", "04352", "04532")
SIGNS = 32262998
AXES = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
ORIGIN = (0, 0, 0)
BACK = (-1, 0, 0)


def add(x, y):
    return tuple(i + j for i, j in zip(x, y))


def distance(x, y):
    return sum(abs(i - j) for i, j in zip(x, y))


def signed(axis, flip):
    return tuple(-n for n in axis) if flip else axis


def extend(counts, depth, sites, center, axes, previous):
    counts[depth] += 1
    available = sites - {center, add(center, signed(axes[0], True))}
    for direction in map(int, ORDERS[previous]):
        step = signed(axes[direction // 2], direction % 2)
        child = add(center, step)
        if child not in available:
            continue
        symbol = direction - 1 if direction else 0
        frame = axes
        if symbol:
            flip = (SIGNS >> (5 * previous + symbol)) & 1
            frame = step, axes[0], signed(axes[3 - direction // 2], flip)
        inherited = {x for x in available if distance(x, child) <= 3}
        extend(counts, depth + 1, inherited, child, frame, symbol)
        available.remove(child)


def main():
    initial = {x for x in product(range(-3, 4), repeat=3)
               if distance(ORIGIN, x) <= 3 and distance(BACK, x) <= 3 and x != BACK}
    assert len(initial) == 37
    for previous in range(5):
        counts = Counter()
        extend(counts, 0, initial, ORIGIN, AXES, previous)
        print("Last symbol", previous, "path counts by length", *map(counts.get, range(max(counts) + 1)))
        assert max(counts) == 6


if __name__ == "__main__":
    main()
