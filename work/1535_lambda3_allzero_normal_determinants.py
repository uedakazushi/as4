import json,sys,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');v=D['symbols'];low={v[0]:0,v[1]:0,v[6]:0};odd=[v[j]for j in(2,3,4,5,7,8,9,10,13)];X=[0,1,2,6,7,9];Y=[3,4,5,8,10,11];C=D['matrix'].subs(low);B=C.extract(X,Y);RD=D['frame'][:,Y]*B[:3,:].T;L=RD[[12,13,14],:].T;R=RD[[3,7,11],:].T;K=s.QQ_I.poly_ring(*odd);LD=DM.from_Matrix(L).convert_to(K);RR=DM.from_Matrix(R).convert_to(K);dl=K.to_sympy(LD.det());dr=K.to_sympy(RR.det());P=D['pfaffian'].as_expr().subs(low);loc=dict(zip(map(str,v),v));qs=[s.expand(s.sympify(text,locals=loc).subs(low))for text in json.loads(Path('certificates/finite_three_simple_lambda3_saturation/even_quadratics.json').read_text())['quadratic_polynomials']];sources=[P]+[q*x for q in qs for x in odd];mons=sorted(set().union(*[set(s.Poly(q,*odd,domain=s.QQ_I).monoms())for q in sources+[dl,dr]]));mat=DM.from_Matrix(s.Matrix([[s.Poly(q,*odd,domain=s.QQ_I).coeff_monomial(mon)for q in sources]for mon in mons])).convert_to(s.QQ_I);out={}
for name,target in(('left',dl),('right',dr)):
 vec=DM.from_Matrix(s.Matrix([s.Poly(target,*odd,domain=s.QQ_I).coeff_monomial(mon)for mon in mons])).convert_to(s.QQ_I);print('DET',name,'MAT_RANK',mat.rank(),'AUG_RANK',mat.hstack(vec).rank(),flush=True)
 if mat.rank()==mat.hstack(vec).rank():
  E,piv=mat.hstack(vec).rref();EM=E.to_Matrix();sol=[s.Integer(0)]*len(sources)
  for row,col in enumerate(piv):
   if col<len(sources):sol[col]=EM[row,len(sources)]
  assert s.expand(sum(co*q for co,q in zip(sol,sources))-target)==0;print('EXACT_DET_IDENTITY',name,'P_COEFF',sol[0],flush=True);out[name]={'P_coefficient':str(sol[0]),'multipliers':list(map(str,sol))}
 else:out[name]={'identity_found':False}
Path('work/1535_lambda3_allzero_normal_determinants_report.json').write_text(json.dumps({'scope':'Degree3QQIpolynomialidentitieswithoutassumingdomainorregularity','L':[[str(q)for q in row]for row in L.tolist()],'R':[[str(q)for q in row]for row in R.tolist()],'detL':str(s.factor(dl)),'detR':str(s.factor(dr)),'identities':out},indent=2)+'\n')
