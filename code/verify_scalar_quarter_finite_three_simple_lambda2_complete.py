"""Full two-support three-simple-point classification,including every special value."""
import json
from pathlib import Path
import sympy as s
import verify_scalar_quarter_finite_three_simple_lambda2_reduction as red
from apolar_quadratic_cover_filtration import certify_quadratic_cover_filtration
from apolar_linear_filtration import certify_apolar_linear_filtration
from exact_multivariate_hilbert import hilbert
from itertools import product
ROOT=Path(__file__).resolve().parents[1];D=red.D;n,t=s.symbols('n t');C=red.curves[0];W=(D['frame']*C*D['frame'].T).applyfunc(s.expand);h=s.Rational(3,2)-2*n;L=s.I*(2*n-1)*(4*n-1)/2;G=(2*n-1)*(4*n-1)*(4*n-3)
ell=lambda tt:s.Matrix([h+tt,(1+s.I)*(-4*n+2*tt+2-s.I)/(4*n-3),-1+s.I,1]);mm=lambda tt:s.Matrix([h-s.I*tt,(-1-s.I)*(-4*s.I*n+2*tt-1+2*s.I)/(4*n-3),-1-s.I,1]);points=[s.eye(4)[:,j]for j in range(3)]+[ell(-t),mm(-t),mm(t),ell(t)]
subsets={1:(0,),2:(1,),39:(0,5,6),10:(0,3),13:(0,6),46:(1,4,6),16:(1,4),17:(1,5),58:(0,1,2,3),30:(0,1,3),31:(0,1,4)};spaces={0:s.zeros(0,4)}|{j:s.Matrix.vstack(*[points[k].T for k in subset])for j,subset in subsets.items()};table={58:(30,2,58),30:(10,1,46),46:(16,6,31),31:(16,0,39),39:(13,5,30),13:(1,6,16),16:(2,4,10),10:(1,3,17),17:(2,5,13),2:(0,1,2),1:(0,0,1)}
report=certify_quadratic_cover_filtration(list(W),n,t,L,spaces,points,table,58,G)
a=s.Symbol('a');sample={n:s.Integer(0),t:(1+s.I)/2};S0={j:S.subs(sample).applyfunc(s.simplify).xreplace({s.I:a*a})for j,S in spaces.items()};P0=[p.subs(sample).applyfunc(s.simplify).xreplace({s.I:a*a})for p in points];independent=certify_apolar_linear_filtration(s.Matrix(list(W.subs(n,0))).xreplace({s.I:a*a}),a,S0,P0,table,58)
# The only remaining rank-six exceptional value fails the prescribed Hilbert series.
R=(D['frame']*C.subs(n,s.Rational(3,4))[:,:6]).applyfunc(s.expand);K=s.QQ_I;relations=[[(i,j,K.from_sympy(R[4*i+j,k]))for i,j in product(range(4),repeat=2)if R[4*i+j,k]!=0]for k in range(6)];dims,stages=hilbert(relations,K,4);assert dims==[1,4,10,20,37]
certificate={'status':'PASS','scope':'Complete simple3_lambda2:W2_p,p!=0,+/-1,p~1/p,AutGm²;M_n,n!=1/4,1/2,3/4,nunique,AutGm;families separated byv0.','primitive_reduction_certificate':'certificates/scalar_quarter_finite_three_simple_lambda2_reduction_certificate.json','whole_parameter_regular_curve':report,'independent_M0_eighth_root_replay':independent,'M_3quarter_exclusion':{'dimensions':dims,'stages':stages},'point_vectors':[[str(co)for co in p]for p in points],'ideal_generating_subsets':subsets,'limitations':['Independent audit,novelty search,andglobal classification remain open.']};(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda2_complete_certificate.json').write_text(json.dumps(certificate,indent=2,default=str)+'\n');print('PASS:complete lambda2,whole quadratic-cover Koszulfiltration,all exceptions,fulliso/Aut')
