from pathlib import Path
import json,sympy as s
from flint import fmpq_mat
v=s.symbols('v0:12');loc={str(q):q for q in v};old=json.loads(Path('work/2711_closed_fiber_quadratic_proposals.json').read_text())['quadrics'];proof58=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_fixed_x1_y1_complete.json').read_text())['quadratic_targets'];proof9=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_fixed_x1_y1_u11_complete.json').read_text())['quadratic_targets'];mon=[v[i]*v[j]for i in range(12)for j in range(i,12)]
def mat(words):
 pol=[s.Poly(s.sympify(q.replace('^','**'),locals=loc),*v,domain=s.QQ)for q in words];return fmpq_mat([[str(p.coeff_monomial(m))for m in mon]for p in pol])
a=mat(old).rank();b=mat(proof58+proof9).rank();c=mat(old+proof58+proof9).rank();assert a==b==c==67;Path('work/2812_fixed_quadric_span_corollary.json').write_text(json.dumps({'status':'PASS_QQ_ALL67_OLD_QUADRICS_SPANNED_BY_PROVED58_PLUS9','old_rank':a,'proved_basis_rank':b,'union_rank':c,'scope':'At fixedx=y1 all67quadrics now necessary onPunit as QQlinear combinations of already proved identities; no parameter generalization.'},indent=2)+'\n');print('EXACT_QQ_ALL67_NECESSITY_SPAN_COROLLARY_PASS',a,b,c)
