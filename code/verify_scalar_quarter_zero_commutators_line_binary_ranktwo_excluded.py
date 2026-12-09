"""Exclude the whole Q2 projection by all primitive rank-six Pfaffians over Q."""
import json
from itertools import combinations
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct, Y
from scalar_quarter_nonreduced_211_cas import replay

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_zero_commutators_line_binary_ranktwo_excluded'
a, b, c, d = Y
D = reconstruct([a*a, b*b, a*c, a*d, b*c, b*d])
assert D['kernel'].cols == 17
polys = {}
for indices in combinations(range(12), 8):
    p = D['pfaffian_function'](indices)
    if p:
        p = p.monic()
        polys[tuple(p.terms())] = p
assert len(polys) == 479
h = s.Symbol('h')
variables = (*D['symbols'], h)
def fmt(expr):
    # Clear denominators BEFORE printing, including exponent-adjacent fractions.
    return s.sstr(s.Poly(expr, *variables, domain=s.QQ).clear_denoms()[1].as_expr()).replace('**', '^')
script = 'ring r=0,(' + ','.join(map(str, variables)) + '),dp;\n'
script += 'ideal I=' + ','.join(fmt(p.as_expr()) for p in polys.values())
script += ',' + fmt(h * D['SS_Pfaffian'] - 1) + ';\n'
script += '''ideal G=slimgb(I);
if(reduce(poly(1),G)!=0){ERROR("Expected unit ideal");}
ideal RED=reduce(I,G);
for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Original equation");}}
print("C0_LINE_BINARY_RANKTWO_EXCLUSION_PASS");quit;
'''
record = replay(script, 'all_primitive_Pfaffians', SLUG,
                'C0_LINE_BINARY_RANKTWO_EXCLUSION_PASS', timeout=45)
report = {'status': 'PASS', 'scope': 'Entire c0 scalar +/-i projection '
          'U=<a^2,b^2,ac,ad,bc,bd> has no rank-six top with invertible SS block.',
          'full_kernel_dimension': 17, 'primitive_quartic_count': 479,
          'exact_QQ_unit_replay': record, 'proof_status': 'proof_written',
          'audit_status': 'pending', 'novelty_status': 'unsearched',
          'limitations': ['Other four line projections are not excluded by this result.',
                         'Global AS4 classification remains incomplete.']}
(ROOT / 'certificates' / (SLUG + '_certificate.json')).write_text(
    json.dumps(report, indent=2) + '\n')
print('PASS entire Q2 line projection excluded over Q', flush=True)
