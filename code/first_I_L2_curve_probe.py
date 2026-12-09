#!/usr/bin/env python3
"""Reconstruct the L0=Z=0, L2!=0 chart; generate bounded Singular probes.

This is an exact input generator, not a classification verifier. Numerical
specializations and timeouts must never be reported as a closed-value proof.
"""
import argparse
from functools import cache
import hashlib
import itertools
import json
from pathlib import Path
import re
import sympy as s
from flint import fmpq_mpoly_ctx, fmpq_mpoly

ROOT = Path(__file__).resolve().parents[1]
FAMILY = 'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'
QUADRICS = 'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'


def generate(destination):
    r, t = s.symbols('r t')
    v = s.symbols('v0:12')
    x, y = r*r+2/r, 2*r+r**-2
    family, quadrics = [json.loads((ROOT/p).read_text()) for p in (FAMILY, QUADRICS)]
    def parse(text):
        return s.sympify(text.replace('^', '**'), locals={'x': x, 'y': y, 't': t, **{str(a): a for a in v}})
    forms = [sum(parse(c)*a for c, a in zip(row, v)) for row in family['linear_rows']]
    # Homogeneity permits L2=1 on L2!=0 over a field. The substitutions use
    # only r and t denominators, both units on the S21 domain.
    v11 = s.cancel((forms[0]+2*t*v[11])/(2*t))
    v10 = s.cancel(1-(forms[2]-v[10]))
    v2 = s.cancel((-2*y/3-(forms[1]-s.Rational(2, 3)*v[2]).subs(v[11], v11))*s.Rational(3, 2))
    substitution = {v[11]: v11, v[10]: v10, v[2]: v2}
    for form, expected in zip(forms, (0, -2*y/3, 1)):
        assert s.cancel(form.subs(substitution, simultaneous=True)-expected) == 0
    variables = [a for a in v if a not in substitution]
    raw_q = quadrics['known_six_quadrics']+[a['quadric'] for a in quadrics['records']]+[quadrics['reflected_quadric']]
    reduced_q = [str(s.Poly(s.expand(parse(z).subs(substitution, simultaneous=True)), *variables).as_expr()) for z in raw_q]
    context = fmpq_mpoly_ctx.get(tuple(map(str, variables))+('r', 't'))
    zero, one = context.constant(0), context.constant(1)
    matrix = [[zero for _ in range(12)] for _ in range(12)]
    for (i, j), row in zip(itertools.combinations(range(12), 2), family['global_kernel_numerator']):
        expr = sum(parse(c)*a for c, a in zip(row, v))
        expr = s.expand(r**12*t*expr.subs(substitution, simultaneous=True))
        matrix[i][j] = fmpq_mpoly(str(expr).replace('**', '^'), context)
        matrix[j][i] = -matrix[i][j]
    @cache
    def pf(indices):
        if not indices:
            return one
        return sum(((-1)**(j+1)*matrix[indices[0]][indices[j]]*
                    pf(indices[1:j]+indices[j+1:]) for j in range(1, len(indices))), zero)
    pivot = pf(tuple(range(6)))
    residuals = [pf(tuple(range(6))+(i, j)) for i, j in itertools.combinations(range(6, 12), 2)]
    destination.mkdir(parents=True, exist_ok=True)
    model = {'status': 'EXACT_INPUT_RECONSTRUCTED_NOT_AS_PROOF',
             'inputs': {p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in (FAMILY, QUADRICS)},
             'substitution': {str(a): str(b) for a, b in substitution.items()},
             'variables': list(map(str, variables)), 'Phi_scaling': 'r^12*t',
             'Q': reduced_q, 'F': list(map(str, residuals)), 'P': str(pivot),
             'limits': ['P unit is imposed by w*P-1. No assumption on A01 is needed for these original-Pfaffian equations.',
                        'Generic coefficient-field std=1 alone gives no whole closed-curve result.',
                        'L2=1 is the projective normalization on L2 nonzero, not an extra AS condition.']}
    (destination/'system.json').write_text(json.dumps(model, ensure_ascii=False, indent=2)+'\n')
    # Singular lexes 3/16 as a rational number even in t^3/16. Parenthesize
    # integer exponents so the rational token cannot become the exponent.
    def render(z):
        return re.sub(r'\^(\d+)', r'^(\1)', str(z).replace('**', '^'))
    for case in ('generic', 't3', 'mod'):
        coefficients = {'generic': '(0,r,t)', 't3': '(0,r)', 'mod': '1009'}[case]
        def qtext(z):
            if case == 'generic':
                return render(z)
            expr = s.sympify(z).subs(t, 5 if case == 'mod' else 3)
            if case == 'mod':
                expr = expr.subs(r, 3)
                expr = s.Poly(expr, *variables, domain=s.QQ).clear_denoms()[1].as_expr()
            return render(expr)
        def ptext(z):
            if case == 'generic':
                return render(z)
            return render(z.subs({'t': 3} if case == 't3' else {'r': 3, 't': 5}))
        generators = [qtext(z) for z in reduced_q]+[ptext(z) for z in residuals]+['w*('+ptext(pivot)+')-1']
        lines = ['ring R='+coefficients+',('+','.join(map(str, variables))+',w),dp;',
                 'option(redSB);', 'ideal I='+','.join(generators)+';',
                 'ideal G=std(I);', 'size(G);', 'G;', 'quit;']
        (destination/(case+'.sing')).write_text('\n'.join(lines)+'\n')
    print('GENERATED exact normalized system and three probes; no AS or closed-curve theorem proved')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=ROOT/'work/first_I_L2_curve')
    generate(parser.parse_args().output)
