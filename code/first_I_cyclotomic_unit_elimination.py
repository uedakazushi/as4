#!/usr/bin/env python3
"""Bounded sparse elimination using only units in the stated S21 localization."""
import argparse
import json
from pathlib import Path
import time

from first_I_cyclotomic_field import ZERO, ONE, fold, CF
from first_I_cyclotomic_PID_probe import source_data, UNIT_POLYNOMIAL
from first_I_cyclotomic_marker_probe import source_data as marker_source_data
import cyclotomic_polynomial as P


def run(scratch, model=8, markers=False, budget=300, bezout=False):
    start = time.monotonic()
    assert model == 8 or not markers
    generator = marker_source_data if markers else source_data
    columns, targets, monomials = generator(scratch, 'kernel' if model == 8 else 'original')
    nc, nt = len(columns), len(targets)
    index = {m: i for i, m in enumerate(monomials)}
    rows = [dict() for _ in monomials]
    support = [set() for _ in range(nc+nt)]
    for j, column in enumerate(columns+targets):
        for m, c in column.items():
            i = index[m]
            rows[i][j] = c
            support[j].add(i)
    active = set(range(len(rows)))
    unit = fold(UNIT_POLYNOMIAL).u
    assert unit.degree() == 6
    cache = {}
    def allowed(c):
        assert c, 'zero is not a unit'
        key = (tuple(c.u), tuple(c.v), tuple(c.d))
        if key not in cache:
            p = c.u*c.u-c.u*c.v+c.v*c.v
            for original in (p, c.d):
                remaining = original
                while remaining.degree() > 0:
                    g = remaining.gcd(unit)
                    if g.degree() < 1:
                        break
                    remaining = remaining//g
                if remaining.degree() > 0:
                    cache[key] = False
                    break
            else:
                cache[key] = True
        return cache[key]
    pivots, combinations = [], []
    while True:
        if time.monotonic()-start > budget:
            print('BOUNDED_INCOMPLETE', len(pivots), 'pivots', flush=True)
            break
        best = None
        # Constant entries first keep the coefficient growth and denominators
        # small. Polynomial entries are admitted only if both norm and
        # denominator are products of the six declared unit factors.
        for constants in (True, False):
            if bezout and not constants:
                break
            for i in sorted(active):
                row = rows[i]
                for j, c in row.items():
                    if j >= nc:
                        continue
                    constant = max(c.u.degree(), c.v.degree(), c.d.degree()) <= 0
                    if constants != constant or (not constant and not allowed(c)):
                        continue
                    score = ((len(row)-1)*(len(support[j])-1),
                             max(c.u.degree(), c.v.degree()), i, j)
                    if best is None or score < best[0]:
                        best = score, i, j
            if best is not None:
                break
        if best is None and bezout:
            for h in sorted(active, key=lambda h: len(rows[h])):
                choices = sorted((j for j in rows[h] if j < nc),
                                 key=lambda j: max(rows[h][j].u.degree(), rows[h][j].v.degree()))
                if len(choices) < 2:
                    continue
                j1, j2 = choices[:2]
                a, b = rows[h][j1], rows[h][j2]
                common = a.d*b.d
                # a=A/common and b=B/common. Both numerators here are
                # polynomials; common is a product of declared units.
                aa = P.numerator(type(a)(a.u*b.d, a.v*b.d))
                bb = P.numerator(type(b)(b.u*a.d, b.v*a.d))
                g, s, t = P.extended_gcd(aa, bb)
                pivot_candidate = P.to_field(g)*CF(ONE.u, d=common)
                if not allowed(pivot_candidate):
                    continue
                aq, ar = P.divide(aa, g)
                bq, br = P.divide(bb, g)
                assert not ar and not br
                ss, tt, ap, bp = map(P.to_field, (s, t, aq, bq))
                assert ss*ap+tt*bp == fold('1')
                for r in list(support[j1] | support[j2]):
                    old1, old2 = rows[r].get(j1, ZERO), rows[r].get(j2, ZERO)
                    for col, value in ((j1, ss*old1+tt*old2), (j2, -bp*old1+ap*old2)):
                        if value:
                            rows[r][col] = value
                            support[col].add(r)
                        else:
                            rows[r].pop(col, None)
                            support[col].discard(r)
                assert rows[h][j1] == pivot_candidate and j2 not in rows[h]
                combinations.append([len(pivots), h, j1, j2])
                best = (0, 0, h, j1), h, j1
                print('EXACT_BEZOUT_UNIT', len(pivots), 'row', h, flush=True)
                break
        if best is None:
            print('NO_FURTHER_DECLARED_UNIT_PIVOT', len(pivots), flush=True)
            break
        _, i, j = best
        pivot = rows[i][j]
        assert allowed(pivot)
        inverse = pivot.inverse()
        normalized = {k: c*inverse for k, c in rows[i].items() if k != j}
        for h in list(support[j]):
            if h == i:
                continue
            row = rows[h]
            coefficient = row.pop(j)
            for k, c in normalized.items():
                value = row.get(k, ZERO)-coefficient*c
                if value:
                    row[k] = value
                    support[k].add(h)
                elif k in row:
                    del row[k]
                    support[k].discard(h)
        for k in rows[i]:
            support[k].discard(i)
        rows[i] = {}
        active.remove(i)
        support[j].clear()
        pivots.append([i, j])
        if len(pivots) % 10 == 0:
            print('EXACT_UNIT_PIVOTS', len(pivots), 'remaining_entries', sum(len(rows[h]) for h in active),
                  'seconds', round(time.monotonic()-start, 3), flush=True)
    errors = [(i, j-nc) for i in active for j in rows[i] if j >= nc]
    result = {'status': 'EXACT_LOCALIZED_SOURCE_MEMBERSHIP' if not errors else 'INCOMPLETE',
              'model': model, 'marker_coordinates': markers, 'pivots': pivots,
              'bezout_combinations': combinations,
              'remaining_target_entries': errors, 'remaining_rows': sorted(active),
              'seconds': time.monotonic()-start}
    (scratch/'unit_elimination_report.json').write_text(json.dumps(result, indent=2)+'\n')
    print(result['status'], 'target_errors', len(errors), 'seconds', round(result['seconds'], 3), flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scratch', type=Path, required=True)
    parser.add_argument('--model', type=int, choices=[8, 9], default=8)
    parser.add_argument('--markers', action='store_true')
    parser.add_argument('--budget', type=int, default=300)
    parser.add_argument('--bezout', action='store_true')
    args = parser.parse_args()
    result = run(args.scratch.resolve(), args.model, args.markers, args.budget, args.bezout)
    raise SystemExit(0 if result['status'] == 'EXACT_LOCALIZED_SOURCE_MEMBERSHIP' else 1)
