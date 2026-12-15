"""Split line-oriented candidates into the exact ordered outputs of a rule."""
import argparse
from itertools import islice
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("outputs", type=Path, nargs="+")
    args = parser.parse_args()
    with args.source.open("rb") as stream:
        base, extra = divmod(sum(1 for _ in stream), len(args.outputs))
        stream.seek(0)
        for index, output in enumerate(args.outputs):
            output.parent.mkdir(parents=True, exist_ok=True)
            with output.open("wb") as dest:
                dest.writelines(islice(stream, base + (index < extra)))


if __name__ == "__main__":
    main()
