#!/usr/bin/env python3
"""Finite-degree necessary-condition probe for tangent RP1, NOT an AS test.

Uses the exact six actual relations reconstructed in the sibling
verify_semisimple_direct345_tangent_filtration_obstruction.py from as4 main
ed46ac6b50c4348530a21175dbc5dc9285bed2d9, Direct345 (RP1)/(RP2).
The relation-insertion loop below is the construction in
code/verify_semisimple_direct349_tangent_filtration.py:exclude_open_signs,
with the fixed degree 5 replaced by the supplied degree. No Groebner search.

Default: exact QQ specialization B=2, degrees 3,4,5.
Generic mode uses QQ(B). Impose an external runtime limit, for example:
  timeout 45s python3 code/probe_semisimple_direct345_tangent_hilbert.py --generic --degrees 4 5
Output is flushed after each completed degree. A timed-out degree is not a
result. Expected dimensions alone do not prove Koszulness, AS regularity,
all-degree Hilbert series, or validity at other closed parameter values.
"""

import argparse
import json
import time

import sympy as sp
from sympy.polys.domains import QQ
from sympy.polys.matrices import DomainMatrix

from verify_semisimple_direct345_tangent_filtration_obstruction import build_relations


def insertion_matrix(degree, relations):
    entries = {}
    row = 0
    for pos in range(degree - 1):
        for pre in range(4**pos):
            for suf in range(4**(degree - 2 - pos)):
                for rel in range(6):
                    for word in range(16):
                        value = relations[word, rel]
                        if value:
                            col = (16*pre + word)*4**(degree - 2 - pos) + suf
                            entries[row, col] = value
                    row += 1
    return sp.SparseMatrix(row, 4**degree, entries)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generic', action='store_true')
    parser.add_argument('--point', default='2', help='rational B value in point mode')
    parser.add_argument('--degrees', nargs='+', type=int, choices=[3,4,5,6], default=[3,4,5])
    args = parser.parse_args()
    b, relations = build_relations()
    if args.generic:
        field = QQ.frac_field(b)
        scope = 'generic QQ(B)'
    else:
        point = sp.Rational(args.point)
        if point*(2*point**2 + 1) == 0:
            parser.error('point lies outside tangent RP1')
        relations = relations.subs(b, point)
        field = QQ
        scope = 'exact QQ point B=' + str(point) + ' only'
    for degree in args.degrees:
        start = time.monotonic()
        matrix = insertion_matrix(degree, relations)
        rank = DomainMatrix.from_Matrix(matrix).convert_to(field).rank()
        print(json.dumps({
            'scope':scope,
            'degree':degree,
            'relation_matrix_shape':matrix.shape,
            'rank':rank,
            'quotient_dimension':4**degree-rank,
            'expected_dimension':int(sp.binomial(degree+3,3)),
            'seconds':time.monotonic()-start,
            'meaning':'finite-degree necessary condition only; no AS/Koszul conclusion',
        }), flush=True)


if __name__ == '__main__':
    main()
