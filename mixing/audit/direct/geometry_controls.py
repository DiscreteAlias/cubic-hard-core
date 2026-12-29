#!/usr/bin/env python3
"""Exercise the geometry checker on temporary, intentionally damaged witnesses."""

from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tempfile


def fail(checker, trie, classes, graph, label, reason):
    p = subprocess.run([checker, trie, classes, graph], text=True, capture_output=True)
    if p.returncode != 1 or p.stderr.strip() != 'ERROR '+reason:
        raise ValueError(f'{label}: unexpected result {p.stdout} {p.stderr}')
    print(label, '-> rejected ('+reason+')', flush=True)


def main(checker, trie, classes, graph):
    with tempfile.TemporaryDirectory() as temp:
        damaged_trie = Path(temp) / 'bad.bin'
        shutil.copyfile(trie, damaged_trie)
        # Turn the continuable prefix 0000 into a forbidden word.
        with damaged_trie.open('r+b') as f:
            node = 0
            for _ in range(3):
                f.seek(20*node)
                node, = struct.unpack('=i', f.read(4))
                if node <= 0:
                    raise ValueError('missing prefix 000')
            f.seek(20*node)
            f.write(struct.pack('=i', -1))
        fail(checker, damaged_trie, classes, graph, 'forbid three straight steps',
             'invalid first-deletion rejection')
        damaged_trie.unlink()
        damaged_graph = Path(temp) / 'bad.txt'
        with graph.open('rb') as inp, damaged_graph.open('wb') as out:
            out.write(inp.readline())
            if inp.readline() != b'5 1 2 3 4 5\n':
                raise ValueError('unexpected class-zero row')
            out.write(b'5 2 2 3 4 5\n')
            shutil.copyfileobj(inp, out)
        fail(checker, trie, classes, damaged_graph, 'duplicate one quotient edge',
             'child multiset mismatch')


if __name__ == '__main__':
    main(*(Path(s).resolve() for s in sys.argv[1:]))
