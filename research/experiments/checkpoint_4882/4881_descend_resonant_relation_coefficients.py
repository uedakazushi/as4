from pathlib import Path
import json,sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
r=S.Symbol('r');u=S.Symbol('u');ctx=fmpq_mpoly_ctx.get(('h',));data=json.load(open('work/4879_resonant_curve_relation_normal_forms.json'));record=next(a for a in data['records']if a['generator_h_scaling_direction']==-1);assert record['all_coefficients_descend_to_u_h3']
def descend(a):
 polys=[fmpq_mpoly(a[name],ctx)for name in ['real','imag','den']];residues={int(e[0])%3 for e,c in polys[-1].to_dict().items()if c};assert len(residues)==1;k=residues.pop()
 for p in polys:assert all(int(e[0])%3==k for e,c in p.to_dict().items()if c)
 def convert(p):return sum((S.Rational(str(c))*u**((int(e[0])-k)//3)for e,c in p.to_dict().items()),S.Integer(0))
 return S.cancel((convert(polys[0])+S.I*convert(polys[1]))/convert(polys[2]))
relations=[[{'word':term['word'],'coefficient':str(S.factor(descend(term['a'])+r*descend(term['b'])))}for term in row]for row in record['relations']]
report={'status':'PASS_EXACT_RELATION_DESCENT_TO_QQ_I_SQRT2_U_H3_NOT_ALLCLOSED_AS_PROOF','generator_scaling':'old relation coefficients multiplied by h^(-w_i-w_j), weights(0,2,2,1); exact RREF','relations':relations};Path('work/4881_resonant_curve_descended_relations.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'])
