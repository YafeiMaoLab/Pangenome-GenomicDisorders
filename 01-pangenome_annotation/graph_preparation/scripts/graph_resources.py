"""Build a node-sequence LMDB from the current run's GFA segments."""
import sys
from pathlib import Path
import lmdb
import msgpack

def build_db(graph, output):
    if Path(output).exists():
        raise FileExistsError(output)
    with lmdb.open(output, map_size=100 * 1024**3) as db:
        txn = db.begin(write=True)
        count = 0
        try:
            with open(graph, 'rb') as source:
                for line in source:
                    if not line.startswith(b'S\t'):
                        continue
                    _, key, sequence, *_ = line.rstrip(b'\r\n').split(b'\t')
                    if sequence == b'*' or not txn.put(key, msgpack.packb(sequence.decode()), overwrite=False):
                        raise ValueError(f'Missing sequence or duplicate node: {key!r}')
                    count += 1
                    if count % 100000 == 0:
                        txn.commit()
                        txn = db.begin(write=True)
            if not count:
                raise ValueError('GFA contains no sequence segments')
            txn.commit()
        except BaseException:
            txn.abort()
            raise

if __name__ == '__main__':
    build_db(*sys.argv[1:])
