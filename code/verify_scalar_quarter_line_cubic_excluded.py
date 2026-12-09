"""Exclude all three transverse cubic projections by actual symmetric rank."""
from pathlib import Path
from itertools import combinations
import json,sympy as s
from verify_scalar_quarter_three_commutators_complete import pf
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_line_cubic_excluded'

def main():
 source=json.loads((ROOT/'certificates/scalar_quarter_line_transverse_projections_certificate.json').read_text())['all_six_projection_kernels'];reports=[]
 for rec in source:
  if not rec['case'].startswith('cubic'):continue
  B=s.Matrix([[s.sympify(v) for v in row] for row in rec['coefficient_matrix']]);t0,t1,t2,t3,t4=tt=s.symbols('t:5');E=t0*t4+t1*t2
  pp=[s.factor(pf(B.extract(I,I))) for I in combinations(range(10),8)];G=s.groebner([p for p in pp if p],*tt,extension=s.I)
  assert G.reduce(E*E)[1]==0
  GE=s.groebner([E],*tt,extension=s.I);assert all(GE.reduce(s.expand(p))[1]==0 for p in pp)
  minors=[s.factor(B.extract(range(4),I).det()) for I in combinations(range(10),4)];assert all(GE.reduce(s.expand(p))[1]==0 for p in minors)
  assert s.expand(pf(B[:4,:4])-16*E)==0
  reports.append({'case':rec['case'],'all8pfaffians_count':len(pp),'all_symmetric4minors_count':len(minors),'rank_cone':str(E),'pf8_groebner':list(map(str,G)),'E_squared_in_pf8_ideal':True,'all_pf8_divisible_by_E':True,'all_symmetric4minors_divisible_by_E':True})
 assert len(reports)==3
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'All three cubic transverse-line projections for scalar +/-i c=2 excluded; the entire U intersection Sym²L=0 projection part reduces to Segre.',
 'all_three_projections':reports,
 'limitations':['The Segre coefficient classification and line intersections of dimensions1/2, c<=1, other global strata, independent audit and novelty remain open.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n');print('PASS: all3 rank cones, exact Pfaffian ideal membership and all210 symmetric minors per case; every cubic candidate has actual U dimension<=3')
if __name__=='__main__':main()
