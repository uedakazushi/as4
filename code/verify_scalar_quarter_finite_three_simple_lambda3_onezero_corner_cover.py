"""Exact QQ coverage of the one-zero r=1, ell=-1 rank-drop corner.

Recompute its rank-four cross kernel before specialization. Saturations keep
physical z*PfSS=1. These are necessary equations; regularity is separate.
"""
import json
from pathlib import Path
from itertools import combinations
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'simple3_lambda3');v=D['symbols'];low={v[0]:0,v[1]:1,v[6]:1};odd=[v[j]for j in(2,3,4,5,7,8,9,10,13)];C=D['matrix'].subs(low);ids=[0,1,2,9];Y=[6,7,3,4,5,8,10,11];AI=DM.from_Matrix(C.extract(ids,ids)).convert_to(s.QQ).inv().to_Matrix();S=(C.extract(Y,Y)-C.extract(Y,ids)*AI*C.extract(ids,Y)).applyfunc(s.expand);lines=[s.expand(S[1,j]+S[0,j])for j in range(2,8)];M=s.Matrix([[s.diff(q,x)for x in odd]for q in lines]);EM,piv=DM.from_Matrix(M).convert_to(s.QQ).rref();EM=EM.to_Matrix();assert len(piv)==4;freeodd=[odd[j]for j in range(9)if j not in piv];sol={odd[idx]:s.expand(-sum(EM[row,j]*odd[j]for j in range(9)if j not in piv))for row,idx in enumerate(piv)};assert freeodd==[v[j]for j in(7,8,9,10,13)]
assert sol=={v[2]:-v[7],v[3]:v[10]+v[13]+v[9]/2,v[4]:-v[10]-v[13]+v[8]+v[9]/2,v[5]:-v[10]/2+v[13]/2+3*v[9]/4}
loc=dict(zip(map(str,v),v));five=[]
for kind in('odd_quadratics','even_quadratics'):
 data=json.loads((ROOT/'certificates/finite_three_simple_lambda3_saturation'/f'{kind}.json').read_text());five.extend(D['ring'].from_expr(s.sympify(q,locals=loc))for q in data['quadratic_polynomials'])
assert len(five)==5;cases=[]
for zero in(True,False):
 free=[q for q in freeodd if not(zero and q==v[7])]+[v[11],v[12],v[14]];R,*_=ring(free,s.QQ);images={v[j]:R.from_expr(s.sympify(low.get(v[j],sol.get(v[j],v[j]))).subs(v[7],0)if zero else s.sympify(low.get(v[j],sol.get(v[j],v[j]))))for j in range(15)}
 def evaluate(poly):
  out=R.zero
  for mon,co in poly.terms():
   term=R(co)
   for var,e in zip(v,mon):
    if e:term*=images[var]**e
   out+=term
  return out
 CP=[[evaluate(D['ring'].from_expr(q))for q in row]for row in D['matrix'].tolist()];SP=[[CP[j][k]-sum((CP[j][a]*R(AI[ia,ib])*CP[b][k]for ia,a in enumerate(ids)for ib,b in enumerate(ids)),R.zero)for k in Y]for j in Y];Q=[]
 for a,b,c,d in combinations(range(8),4):Q.append(SP[a][b]*SP[c][d]-SP[a][c]*SP[b][d]+SP[a][d]*SP[b][c])
 Q.extend(evaluate(q)for q in five);P=evaluate(D['pfaffian'])
 def integer(poly):
  den=s.ilcm(*[s.Rational(co).q for co in poly.values()])if poly else 1
  return s.sstr((poly*den).as_expr()).replace('**','^'),den
 equations=[integer(q)[0]for q in Q if q];ptext,pden=integer(P);equations.append('z*('+ptext+')-'+str(pden));names=list(map(str,free))+['z']
 if not zero:equations.append('y*v7-1');names.append('y')
 script='ring T=0,('+','.join(names)+'),dp;ideal J='+','.join(equations)+';ideal G=slimgb(J);'
 if zero:script+='if(reduce(poly(1),G)!=0){ERROR("Unitexpected");}'
 else:
  k=v[10]+v[13];targets=[2*v[8]*k+1,v[9]-2*k,4*v[13]*k-v[14],16*v[7]*k**3+(4*k*k+1)*v[14],v[14]**2-(4*k*k+1)**2,v[11]+v[12]-2*v[7]*v[13]-4*v[13]**2+4,v[11]-v[12]-v[7]*(v[8]-2*k)];script+='ideal TARGET='+','.join(integer(R.from_expr(q))[0]for q in targets)+';ideal RED=reduce(TARGET,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Targetnotnecessary");}}'
 script+='print("ONEZERO_CORNER_COVER_PASS");quit;';cases.append(replay(script,'v7zero'if zero else'v7nonzero',subdir='finite_three_simple_lambda3_onezero_corner_elimination',marker='ONEZERO_CORNER_COVER_PASS',timeout=90))
report={'status':'PASS','scope':'Allrank-six/PSSnonzeroonezero-lowr1ell-1cornercandidateslieonthetworationalcurves;familyregularityandisoareseparate','cross_kernel_rank':4,'linear_solutions':{str(q):str(p)for q,p in sol.items()},'strict_QQ_cases':cases,'necessary_equations':['2v8k+1=0','v9=2k','4v13k=v14','16v7k^3+(4k²+1)v14=0','v14²=(4k²+1)²','highsumanddifferenceasstated'],'nonzero_parameter':'k*(4k²+1)!=0forcedbyv7!=0andtheseequations','parameter':'u=k=v10+v13','conclusion':'v14=±(4u²+1);allfifteenvaluesuniquelydetermined;bcidentifiesthetwobranches','limitations':['Otheronezerochartsandallzero-lowstratumareseparate;globalclassification,audit,noveltyremainopen.']}
(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_onezero_corner_cover_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:rankdropcornerwholeQQcoveragebytwoexplicitrationalcurves',flush=True)
