#!/usr/bin/env python3
"""Bounded polynomial-module probe after a constant invertible marker change."""
import argparse
import math
from pathlib import Path
import subprocess

from first_I_cyclotomic_field import ZERO, ONE, fold, CF
import first_I_cyclotomic_PID_probe as probe
from verify_first_I_cyclotomic_exclusion import multiply


MARKERS = [
    ['-k*(k+5)', '3*(k-1)', '0', '2*(k-1)*(k-2)',
     '4*(5*k+4)', '-8*(k+2)', '-2*(11*k+1)', '-2*k*(k-1)'],
    ['-k*(k+2)*(k+3)', '0', '3*(k-1)', '(k-1)*(2*k^2+2*k-3)',
     '4*(5*k^2+10*k+3)', '-2*(4*k^2+17*k+3)', '-4*k*(7*k+5)', '-2*k^2*(k-1)']]


def change(polynomials):
    unit = [tuple(int(j == h) for j in range(8)) for h in range(8)]
    images = [{unit[h]: ONE} for h in range(8)]
    for j, text in zip((1, 2), MARKERS):
        row = [fold(s) for s in text]
        assert row[j] == fold('3*(k-1)') and row[3-j] == ZERO
        inverse = row[j].inverse()
        assert inverse.d.degree() == 0
        images[j] = {unit[h]: -c*inverse for h, c in enumerate(row) if h != j and c}
        images[j][unit[j]] = inverse
    # The inverse image of each marker is exactly its new coordinate.
    for j, text in zip((1, 2), MARKERS):
        output = {}
        for s, image in zip(text, images):
            for m, c in image.items():
                output[m] = output.get(m, ZERO)+fold(s)*c
        assert {m: c for m, c in output.items() if c} == {unit[j]: ONE}
    cache = {(0,)*8: {(0,)*8: ONE}}
    def monomial(e):
        if e not in cache:
            h = next(i for i, v in enumerate(e) if v)
            lower = list(e)
            lower[h] -= 1
            cache[e] = multiply(monomial(tuple(lower)), images[h])
        return cache[e]
    outputs = []
    for polynomial in polynomials:
        output = {}
        for e, coefficient in polynomial.items():
            for m, c in monomial(e).items():
                output[m] = output.get(m, ZERO)+coefficient*c
        outputs.append({m: c for m, c in output.items() if c})
    return outputs


ORIGINAL_SOURCE_DATA = probe.source_data


def source_data(scratch, model='kernel', quadrics_only=False):
    assert model == 'kernel' and not quadrics_only
    columns, targets, monomials = ORIGINAL_SOURCE_DATA(scratch, model, quadrics_only)
    quadrics = []
    for i in range(15):
        q = {}
        for m, c in columns[36*i].items():
            assert m[0] >= 2
            q[(m[0]-2,)+m[1:]] = c
        quadrics.append(q)
    changed = change(quadrics+columns[540:]+targets)
    output = []
    for q in changed[:15]:
        for i in range(8):
            for j in range(i, 8):
                shift = [0]*8
                shift[i] += 1
                shift[j] += 1
                output.append({tuple(a+b for a, b in zip(m, shift)): c for m, c in q.items()})
    output.extend(changed[15:50])
    assert len(output) == 575
    # Scaling a source by a nonzero rational constant preserves its module.
    for i, polynomial in enumerate(output):
        den = math.lcm(*(int(c.d[0]) for c in polynomial.values()))
        content = math.gcd(*(int(p.content())*(den//int(c.d[0]))
                             for c in polynomial.values() for p in (c.u, c.v)))
        scalar = CF.decode([[den], [], [content]])
        output[i] = {m: c*scalar for m, c in polynomial.items()}
    return output, changed[50:], monomials


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scratch', type=Path, required=True)
    parser.add_argument('--singular', required=True)
    parser.add_argument('--characteristic', type=int, default=0)
    parser.add_argument('--omega', type=int, default=374)
    parser.add_argument('--timeout', type=int, default=180)
    args = parser.parse_args()
    probe.source_data = source_data
    path = probe.generate(args.scratch, characteristic=args.characteristic, omega=args.omega,
                          operation='lift', order='degree')
    print('GENERATED constant marker coordinates', path, flush=True)
    subprocess.run([args.singular, '-q', str(path)], cwd=probe.ROOT, check=True, timeout=args.timeout)
