import json,time,sys,itertools
from pathlib import Path
import sympy as s
from flint import fmpq_mat
start=time.monotonic();v=s.symbols('v0:12');selected=json.loads(Path('work/2800_zero_chart_selected_targets.json').read_text());Q=[s.Poly(s.sympify(q.replace('^','**'),locals={str(t):t for t in v}),*v,domain=s.QQ)for q in selected['targets']];mon=[v[i]*v[j]for i in range(10)for j in range(i,10)];A=fmpq_mat([[str(q.coeff_monomial(m))for m in mon]for q in Q]);E,rank=A.rref();piv=[next(j for j in range(E.ncols())if E[i,j])for i in range(rank)];included=[]
for k in range(10):
 row=[s.Rational(int(j==mon.index(v[k]*v[k])))for j in range(len(mon))]
 for i,j in enumerate(piv):
  co=row[j]
  if co:row=[a-co*s.Rational(str(E[i,h]))for h,a in enumerate(row)]
 included.append(not any(row))
print('EXACT_ZERO_U10_SQUARE_MEMBERSHIP',rank,included,time.monotonic()-start,flush=True);assert all(included[1:])
# Affine u10=1: exact QQ Groebner basis of verified necessary quadrics alone.
aff=[s.Poly(q.as_expr().subs({v[10]:1,v[11]:0}),*v[:10],domain=s.QQ).as_expr()for q in Q];print('QQ_AFFINE_ZERO_GB_START',time.monotonic()-start,flush=True);G=s.groebner(aff,*v[:10],order='grevlex',domain=s.QQ);print('QQ_AFFINE_ZERO_GB_DONE',len(G.polys),[str(q.as_expr())for q in G.polys],time.monotonic()-start,flush=True)
p,q=v[8],v[9];model=[v[0]+p-1,v[1]-p-2*q+2,v[2]-p-q+1,v[3]+p+q-1,2*v[4]-p,v[5]-1,v[6]-p-q,v[7]-p-2*q,p*p+q*q+2*q-2,2*p*q+q*q-p-3*q+2];MG=s.groebner(model,*v[:10],order='grevlex',domain=s.QQ);assert all(G.reduce(e)[1]==0 for e in model);assert all(MG.reduce(e)[1]==0 for e in aff);out={'status':'PASS_ORIGINAL_QQ_ZERO_CHART_NECESSARY_IDEAL_NORMALIZATION_AND_MODEL','zero_u10_rank':rank,'zero_u10_square_membership':included,'affine_GB':[str(q.as_expr())for q in G.polys],'model':list(map(str,model)),'seconds':time.monotonic()-start};Path('work/2804_zero_chart_exact_elimination.json').write_text(json.dumps(out,indent=2)+'\n');print('EXACT_ZERO_CHART_NORMALIZATION_AND_CONICS_PASS',time.monotonic()-start,flush=True)
