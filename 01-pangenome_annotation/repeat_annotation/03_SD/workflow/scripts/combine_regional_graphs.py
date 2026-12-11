"""Combine regional views of the same numeric-node graph for preprocessing."""
import hashlib
from pathlib import Path


def combine_graphs(sources, destination):
    nodes = {}
    walks = set()
    with Path(destination).open("wb") as out:
        for source in sources:
            with Path(source).open("rb") as stream:
                for line in stream:
                    if line.startswith(b"S\t"):
                        _, node, rest = line.rstrip(b"\r\n").split(b"\t", 2)
                        sequence = rest.split(b"\t", 1)[0]
                        digest = hashlib.blake2b(sequence, digest_size=16).digest()
                        previous = nodes.get(node)
                        if previous is not None:
                            if previous != digest:
                                raise ValueError(f"Conflicting sequence for node {node!r}")
                            continue
                        nodes[node] = digest
                        out.write(b"S\t" + node + b"\t" + sequence + b"\n")
                    elif line.startswith(b"W\t"):
                        walk = line.rstrip(b"\r\n")
                        key = hashlib.blake2b(walk, digest_size=16).digest()
                        if key not in walks:
                            walks.add(key)
                            out.write(walk + b"\n")
