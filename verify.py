"""Replay an integer upper-bound certificate and check the record snake.

Python 3.10+ with a C++20 compiler (c++). No LP solver or Python packages needed.
"""
import json
import sys
from math import comb
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
DIM = 9
M = 248


def lower_witness():
    endpoints = [0]
    for digit in ''.join((ROOT / 'record.txt').read_text().split()):
        if digit not in '012345678':
            raise ValueError('invalid coordinate in record')
        endpoints.append(endpoints[-1] ^ (1 << int(digit)))
    assert len(set(endpoints)) == len(endpoints) == 192
    for i, first in enumerate(endpoints):
        for j in range(i):
            assert ((first ^ endpoints[j]).bit_count() == 1) == (j == i - 1)
    print('Checked the published lower witness of 191 edges.')


def krawtchouk(j, d):
    return sum((-1)**a * comb(d, a) * comb(DIM-d, j-a)
               for a in range(max(0, j+d-DIM), min(d,j)+1))


def apply_certificate(profiles):
    weights = json.loads((ROOT / 'weights.json').read_text())
    # Equations use arbitrary multipliers and <= rows use nonnegative multipliers.
    inequalities = {f'delsarte_{j}' for j in range(1, 10)} | {'c3'}
    equalities = {'shell_sum','shell_deg','facecount','D_sum','D0','D1','parity'}
    equalities.update(f'paths_{t}' for t in range(4))
    equalities.update(f'outside_{j}' for j in range(6))
    equalities.update(f'distance_{d}' for d in range(2,6))
    assert weights.keys() <= equalities | inequalities
    assert all(type(w) is int for w in weights.values())
    assert all(weights.get(key, 0) >= 0 for key in inequalities)
    def w(key):
        return weights.get(key, 0)

    # Coefficients of exterior-neighbour histogram variables y_i.
    y = []
    for i in range(9):
        c = w('shell_sum') + w('shell_deg') * i
        for j in range(6):
            c -= w(f'outside_{j}') * comb(i,j) * comb(DIM-i,5-j)
        c += w('c3') * {6:-1, 7:4, 8:10}.get(i, 0)
        y.append(c)

    # Coefficients of ordered-pair distance counts.
    distances = []
    for d in range(DIM+1):
        c = w('D_sum') + w('parity') * (-1)**d
        if d == 0: c += w('D0')
        if d == 1: c += w('D1')
        if 2 <= d <= 5: c -= w(f'distance_{d}') * comb(DIM-d,5-d)
        for j in range(1,10):
            c -= w(f'delsarte_{j}') * krawtchouk(j,d)
        distances.append(c)

    # Coefficient of each face profile. Profiles are generated from the cube.
    local_weights = ([w(f'paths_{t}') for t in range(4)]
                     + [w(f'outside_{j}') for j in range(6)]
                     + [w(f'distance_{d}') for d in range(2,6)])
    face_coefficients = []
    for row in profiles:
        assert len(row) == len(local_weights)
        face_coefficients.append(w('facecount') + sum(a*b for a,b in zip(row, local_weights)))
    assert len(set(profiles)) == len(profiles) == 12302
    minima = [min(y), min(distances), min(face_coefficients)]
    assert min(minima) >= 0, minima

    rhs = (w('shell_sum') * (512-M) + w('shell_deg') * (7*M+2)
           + w('facecount') * 16 * comb(9,5)
           + sum(w(f'paths_{t}') * comb(9-t,5-t) * (M-t) for t in range(4))
           + w('D_sum') * M**2 + w('D0') * M + w('D1') * 2*(M-1)
           + w('parity') * (M % 2) + w('c3') * (2*M+96))
    print('Minimum coefficients in the three groups:', *minima)
    assert rhs == -19863252, rhs
    print(f'248 vertices would imply 0 <= {rhs}. The first certificate excludes 247 edges.')


def enumerate_faces():
    with TemporaryDirectory() as tmp:
        program = str(Path(tmp) / 'faces')
        subprocess.run(['c++','-std=c++20','-O3',str(ROOT/'faces.cpp'),'-o',program],
                       check=True)
        data = subprocess.check_output([program],text=True)
    return [tuple(map(int,line.split())) for line in data.splitlines()]


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions for verification.')
    lower_witness()
    apply_certificate(enumerate_faces())
    sys.stdout.flush()
    subprocess.run([sys.executable, '-I', '-B', str(ROOT/'three_point'/'verify.py')],
                   check=True)
