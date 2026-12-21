from collections import defaultdict


def anchor_id(key):
    return key.split('@', 2)[2]


def read_pairs(paths):
    pairs = set()
    for path in paths:
        with path.open() as source:
            for number, line in enumerate(source, 1):
                fields = line.split()
                if not fields:
                    continue
                if len(fields) < 6:
                    raise ValueError(f'{path}:{number}: incomplete SD pair')
                a, b = '@'.join(fields[:3]), '@'.join(fields[3:6])
                if a == b:
                    raise ValueError(f'{path}:{number}: identical original SD ends {a}')
                pairs.add(tuple(sorted((a, b))))
    return pairs


def representatives(keys, edges, pairs):
    nodes = defaultdict(list)
    for key in sorted(keys):
        nodes[anchor_id(key)].append(key)
    parent = {k: k for k in nodes}
    size = dict.fromkeys(nodes, 1)
    blocked = defaultdict(set)
    for a, b in pairs:
        if a in nodes and b in nodes:
            blocked[a].add(b)
            blocked[b].add(a)

    def find(k):
        while k != parent[k]:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    best = {}
    for score, left, right in edges:
        a, b = sorted((anchor_id(left), anchor_id(right)))
        if a != b:
            best[a, b] = max(score, best.get((a, b), 0))
    for a, b in sorted(best, key=lambda k: (-best[k], k)):
        x, y = find(a), find(b)
        if x == y or y in blocked[x]:
            continue
        if size[x] < size[y]:
            x, y = y, x
        parent[y] = x
        size[x] += size[y]
        for mate in blocked.pop(y, ()):
            blocked[mate].discard(y)
            blocked[mate].add(x)
            blocked[x].add(mate)

    chosen = {}
    for k in sorted(nodes):
        chosen.setdefault(find(k), k)
    mapping = {k: chosen[find(k)] for k in nodes}
    for a, b in pairs:
        if mapping.get(a, a) == mapping.get(b, b):
            raise ValueError(f'SD ends collapsed: {a} and {b}')
    keep = [key for k in sorted(nodes) if mapping[k] == k for key in nodes[k]]
    replacements = [(nodes[mapping[k]][0], nodes[k][0])
                    for k in sorted(nodes) if mapping[k] != k]
    return keep, replacements
