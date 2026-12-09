"""Exploratory projective rank-one loci for eight fixed cubic charts.

Run from the repository root with .venv/bin/python. Output goes to work/.
This is not a regularity or classification verifier. Both factors Q and Z
are projectively normalized: recovering B requires restoring a nonzero
overall scalar and the kernel of the residual linear map. The three charts
with variable t are deliberately omitted, including their special values.
"""
import json
from pathlib import Path
import time
import sympy as sp


def main():
    root = Path(__file__).resolve().parents[1]
    destination = root/'work/semisimple22_projective_patches.json'
    destination.parent.mkdir(exist_ok=True)
    q, z, b = sp.symbols('q:4'), sp.symbols('z:6'), sp.symbols('b:16')
    source = json.loads((root/'certificates/semisimple22_reduction_certificate.json').read_text())
    reports = []
    for chart in source['all_sixteen_B_coefficients_retained']:
        if chart['name'] in ('L_full', 'L_line', 'L_resonant_line'):
            continue
        L = sp.sympify(chart['rank_one_residual'], locals={'Matrix': sp.Matrix, 'I': sp.I,
                                                        **{str(value): value for value in b}})
        coefficient_map = sp.Matrix(list(L)).jacobian(b)
        nullspace = coefficient_map.T.nullspace()
        outer = sp.Matrix(q)*sp.Matrix([z])
        equations = [sp.expand((vector.T*sp.Matrix(list(outer)))[0]) for vector in nullspace]
        report = {'name': chart['name'], 'linear_image_rank': coefficient_map.rank(),
                  'bilinear_constraints': list(map(str, equations)), 'patches': []}
        for first_q in range(4):
            for first_z in range(6):
                substitution = ({q[k]: 0 for k in range(first_q)} | {q[first_q]: 1} |
                                {z[k]: 0 for k in range(first_z)} | {z[first_z]: 1})
                polynomials = [sp.expand(f.subs(substitution)) for f in equations]
                variables = q[first_q+1:]+z[first_z+1:]
                started = time.monotonic()
                if variables:
                    gb = sp.groebner(polynomials, *variables, domain=sp.QQ_I, order='lex', method='f5b')
                    basis, empty = list(gb), gb.contains(sp.Integer(1))
                else:
                    empty = any(value != 0 for value in polynomials)
                    basis = [sp.Integer(1)] if empty else []
                report['patches'].append({'first_q': first_q, 'first_z': first_z, 'empty': empty,
                    'variables': list(map(str, variables)), 'GB': list(map(str, basis)),
                    'seconds': round(time.monotonic()-started, 3)})
        reports.append(report)
        destination.write_text(json.dumps(reports, indent=2)+'\n')
        print(chart['name'], 'image rank', report['linear_image_rank'],
              'nonempty projective patches', sum(not patch['empty'] for patch in report['patches']), flush=True)
    print('EXPLORATORY ONLY:', destination)


if __name__ == '__main__':
    main()
