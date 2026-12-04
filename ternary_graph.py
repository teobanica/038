"""Construct the ordinary graph on 836 vertices and check its finite data.

Run with Python 3.8 or later. Give --edges FILE to write its edge list.
Vertex IDs 0 and 1 are the distinguished pair. The operator solution invoked
in the proof is supplied by the Slofstra-Zhang theorem.
"""
import argparse
from collections import Counter
from itertools import product
from pathlib import Path


def incidence_rank(rows):
    a = [list(row) for row in rows]
    rank = 0
    for col in range(len(a[0])):
        pivot = next((i for i in range(rank, len(a)) if a[i][col] % 3), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inverse = a[rank][col] % 3  # 1 and 2 are their own inverses.
        a[rank] = [(v * inverse) % 3 for v in a[rank]]
        for i in range(rank + 1, len(a)):
            scale = a[i][col] % 3
            a[i] = [(x - scale * y) % 3 for x, y in zip(a[i], a[rank])]
        rank += 1
    return rank


def construct(control=False):
    ids = {}
    classes = {}
    edges = set()

    def vertex(key, color=None):
        assert key not in ids
        index = len(ids)
        ids[key] = index
        if color is not None:
            classes.setdefault(color, []).append(index)
        return index

    def join(x, y):
        edge = tuple(sorted((x, y)))
        assert x != y and edge not in edges
        edges.add(edge)

    base_edges = [(i, j) for i in range(4) for j in range(4, 8)]
    incident = [[e for e in base_edges if v in e] for v in range(8)]
    matrix = [[int(v == j) - int(v == i) for i, j in base_edges] for v in range(8)]
    rhs = [1] + [0] * 7
    if control:
        rhs = [row[0] % 3 for row in matrix]  # The charge of one edge.
    assert incidence_rank(matrix) == 7
    assert incidence_rank([row + [b] for row, b in zip(matrix, rhs)]) == (7 if control else 8)

    roots = [vertex(('root', s), ('root',)) for s in range(2)]
    join(*roots)
    for s, root in enumerate(roots):
        for e in base_edges:
            for role in range(3):
                for a in range(3):
                    x = vertex((s, e, role, a), ('edge', e, role))
                    join(root, x)
            for a in range(3):
                join(ids[s, e, 0, a], ids[s, e, 1, a])
                join(ids[s, e, 1, a], ids[s, e, 2, a])
                join(ids[s, e, 2, a], ids[s, e, 0, (a + 1) % 3])
        for v in range(8):
            sign = -1 if v < 4 else 1
            targets = [a for a in product(range(3), repeat=4)
                       if (sign * sum(a) - s * rhs[v]) % 3 == 0]
            assert len(targets) == 27
            for values in targets:
                x = vertex((s, v, values), ('row', v))
                join(root, x)
                for e, value in zip(incident[v], values):
                    join(x, ids[s, e, 0, value])
    assert len(ids) == 722 and len(edges) == 2737 and len(classes) == 57
    tags = []
    for color, members in classes.items():
        tag = vertex(('tag', color))
        tags.append(tag)
        for x in members:
            join(tag, x)
    for i in range(len(tags) - 1):
        spacer = vertex(('spacer', i))
        join(tags[i], spacer)
        join(spacer, tags[i + 1])
    leaf = vertex(('terminal',))
    join(leaf, tags[0])
    return ids, sorted(edges), list(classes.values()), roots


def verify(n, edges, classes, roots):
    neighbors = [set() for _ in range(n)]
    for x, y in edges:
        assert 0 <= x < y < n
        neighbors[x].add(y)
        neighbors[y].add(x)
    reached = {0}
    pending = [0]
    while pending:
        for v in neighbors[pending.pop()] - reached:
            reached.add(v)
            pending.append(v)
    assert len(reached) == n
    assert n == 836 and len(edges) == 3572
    colors = [0] * n
    while True:
        signatures = [(colors[v], tuple(sorted(colors[w] for w in neighbors[v]))) for v in range(n)]
        names = {key: i for i, key in enumerate(sorted(set(signatures)))}
        refined = [names[key] for key in signatures]
        if len(set(refined)) == len(set(colors)):
            break
        colors = refined
    all_classes = Counter(refined)
    assert len(all_classes) == 57 + 114
    for block in classes:
        assert all(refined[x] == refined[block[0]] for x in block)
        assert all_classes[refined[block[0]]] == len(block)
    assert [x for x in range(n) if refined[x] == refined[roots[0]]] == roots
    print("Ordinary graph: 836 vertices, 3572 edges, connected")
    print("Colored core: 722 vertices, 2737 edges, 57 colors")
    print("Distinguished vertices: 0 and 1")
    print("Stable coloring recovers every core color and all 114 added vertices individually")
    print("Ternary ranks of the incidence and augmented matrices: 7 and 8")


def check_solvable_case():
    ids, edges, classes, _ = construct(control=True)
    shift_edge = (0, 4)
    permutation = list(range(len(ids)))
    for key, index in ids.items():
        if key[0] == 'root':
            target = ('root', 1 - key[1])
        elif not isinstance(key[0], int):
            target = key  # The vertices encoding the colors.
        elif len(key) == 4:
            sheet, edge, role, value = key
            shift = (1 - 2 * sheet) * int(edge == shift_edge)
            target = (1 - sheet, edge, role, (value + shift) % 3)
        else:
            sheet, vertex, values = key
            incident = [(i, j) for i in range(4) for j in range(4, 8) if vertex in (i, j)]
            step = 1 - 2 * sheet
            target = (1 - sheet, vertex,
                      tuple((v + step * int(e == shift_edge)) % 3 for e, v in zip(incident, values)))
        permutation[index] = ids[target]
    assert all(permutation[permutation[i]] == i for i in range(len(ids)))
    assert permutation[0] == 1
    assert {tuple(sorted((permutation[x], permutation[y]))) for x, y in edges} == set(edges)
    print("Solvable control: the one-edge translation exchanges the anchors and preserves all edges")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--edges', type=Path)
    args = parser.parse_args()
    ids, edge_list, blocks, anchors = construct()
    verify(len(ids), edge_list, blocks, anchors)
    check_solvable_case()
    if args.edges:
        args.edges.write_text(''.join(f'{x} {y}\n' for x, y in edge_list), encoding='ascii')
