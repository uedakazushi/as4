import sys,json;sys.path.insert(0,'code')
import sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_flag_full');v=D['symbols'];C=D['matrix'];X=[0,1,2,6,7,9];SX=C.extract(list(range(6)),X);K=s.QQ.poly_ring(*v);det=DomainMatrix.from_Matrix(SX).convert_to(K).det().as_expr();print('RAW_DET_FACTOR',s.factor(det),flush=True);r=json.loads(Path('work/1152_simple_full_filtered_Schur_elimination_report.json').read_text());su={s.sympify(q,locals={str(z):z for z in v}):s.sympify(co,locals={str(z):z for z in v})for q,co in r['middle_solutions'].items()};det=s.factor(det.subs(su));print('AFTER_MIDDLE_FACTOR',det,flush=True);pn=s.factor(det.subs({v[0]:1,v[2]:1}));Path('work/1156_simple_full_symmetric_projection_polynomial_det_report.json').write_text(json.dumps({'raw_det':str(det),'normalized_surrogate':str(pn),'reason':'On rank6 with A invertible,Pf(C_SS)=det(C_SX)/Pf(A),so nonzero condition equivalent.'},indent=2)+'\n');print('DET_NORMALIZED_TERMS',len(s.Poly(s.cancel(pn).as_numer_denom()[0],*v).terms()),flush=True)
