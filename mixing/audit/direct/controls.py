#!/usr/bin/env python3
"""Small strict-mode mutations for the pinned verifier after widening its input guard."""

import os
from pathlib import Path
import struct
import subprocess
import sys
import tempfile


def line(zero=100_000_000, **others):
    row = [300_000_000]*32
    row[9] = zero
    for k, value in others.items():
        row[int(k[1:])] = value
    return struct.pack('=32i', *row)


def controls(verify, scratch):
    graph = scratch / 'tiny.txt'
    weights = scratch / 'tiny.cert'

    def test(label, text, data, expected=None, upper=97840000):
        graph.write_text(text, encoding='ascii')
        weights.write_bytes(data)
        result = subprocess.run(
            [verify, graph, '97770048', str(upper), weights, '--strict'],
            capture_output=True, text=True,
            env=dict(os.environ, OMP_NUM_THREADS='1'))
        if expected is None:
            ok = result.returncode == 0 and 'VERIFIED' in result.stdout
        else:
            ok = result.returncode == 1 and expected in result.stderr and not result.stdout
        if not ok:
            raise ValueError(f'{label} failed: {result.stdout} {result.stderr}')
        print(label, '->', 'accepted' if expected is None else 'rejected ('+expected+')')

    one = '2\n1 1\n0\n'
    two = '2\n2 1 1\n0\n'
    valid = line(60_000_000) + line()
    test('one child', one, valid)
    test('same child twice', two, valid, 'endpoint violation row 0 d 2')
    test('missing highest intercept', one, valid[:-4], 'weight length')
    test('trailing certificate byte', one, valid+b'\0', 'trailing weight data')
    test('trailing graph field', one+' 0\n', valid, 'trailing graph data')
    test('out-of-range child', '2\n1 2\n0\n', valid, 'ERROR child')
    test('above activity guard', one, valid, 'lambda range', 97840001)
    test('out-of-range coefficient', one, line(k1=400_000_001)+line(), 'coefficient range')
    test('leaf below minimum', one, line()+line(99), 'leaf violation row 1 k 9')
    # Full test passes. Dropping a child invalidates the parent.
    test('proper subset', two, line(35_000_000)+line(k31=-240_000_000),
         'endpoint violation row 0 d 1')
    # On the last fixture W_9 and W_31 switch close to t=0.4665.
    # Both selected endpoints pass, but the two chords leave a gap.
    test('line crossing', one, line(37_270_000)+line(k31=-86_386_400),
         'crossing violation row 0 d 1 j 467')
    test('line crossing after raising the parent', one,
         line(37_290_000)+line(k31=-86_386_400))


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as path:
        controls(Path(sys.argv[1]).resolve(), Path(path))
