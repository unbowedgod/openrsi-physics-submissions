"""Reconstruct the 50 pair graphs on eight terminals. Derived from local Round 2."""

import json
from itertools import combinations, combinations_with_replacement
from pathlib import Path


PAIRS = list(combinations(range(8), 2))
PAIR_ID = {edge: i for i, edge in enumerate(PAIRS)}
PAIR_MASK = [(1 << i) | (1 << j) for i, j in PAIRS]


def realizations(deg, total):
    left = list(deg)

    def visit(i, graph):
        if i == 8:
            yield graph
            return
        candidates = [j for j in range(i + 1, 8) if left[j] and deg[i] + deg[j] == total]
        for peers in combinations(candidates, left[i]):
            extra = 0
            for j in peers:
                left[j] -= 1
                extra |= 1 << PAIR_ID[i, j]
            yield from visit(i + 1, graph | extra)
            for j in peers:
                left[j] += 1

    yield from visit(0, 0)


def representatives():
    for ascending in combinations_with_replacement(range(8), 8):
        deg = ascending[::-1]
        if sum(deg) < 8 or sum(deg) % 2:
            continue
        sums = {deg[0] + d for d in deg[1:] if d}
        for total in sorted(sums):
            # Every vertex needs deg[i] distinct eligible partners.
            if any(sum(i != j and d + e == total and e > 0 for j, e in enumerate(deg)) < d
                   for i, d in enumerate(deg)):
                continue
            pool = set(realizations(deg, total))
            swaps = []
            for i in range(7):
                if deg[i] != deg[i + 1]:
                    continue
                pairs = []
                for k in range(8):
                    if k in (i, i + 1):
                        continue
                    a = PAIR_ID[tuple(sorted((k, i)))]
                    b = PAIR_ID[tuple(sorted((k, i + 1)))]
                    pairs.append((a, b))
                swaps.append(pairs)
            while pool:
                seed = min(pool)
                pool.remove(seed)
                stack = [seed]
                count = 0
                while stack:
                    graph = stack.pop()
                    count += 1
                    for pairs in swaps:
                        image = graph
                        for a, b in pairs:
                            if ((graph >> a) ^ (graph >> b)) & 1:
                                image ^= (1 << a) | (1 << b)
                        if image in pool:
                            pool.remove(image)
                            stack.append(image)
                yield seed, count


def graph_rows():
    return [sorted(mask for i, mask in enumerate(PAIR_MASK) if graph & (1 << i))
            for graph, _ in representatives()]


if __name__ == "__main__":
    rows = graph_rows()
    saved = json.loads(Path(__file__).with_name("pair_graphs.json").read_bytes())
    if rows != saved or len(rows) != 50:
        raise SystemExit("Pair graph reconstruction failed")
    print("PASS | all 50 stored pair-graph representatives match the degree-sequence generator")
