import sys,json,time,sympy as s
from pathlib import Path
from sympy.polys.rings import ring
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
from exact_gaussian_rational_function import GaussianRationalFunctionField
u,l,z,w=s.symbols('u ell z w');K=GaussianRationalFunctionField(u);U=K.from_sympy(u);L=(U*U-4*U+2)/(U*U-2);W=2+U*(L-1)
def e_univ(expr):
 num,den=s.cancel(expr).as_numer_denom()
 def ev(p):
  out=K.zero
  for co in s.Poly(p,l,domain=s.QQ_I).all_coeffs():out=out*L+K.from_sympy(co)
  return out
 return ev(num)/ev(den)
rec=json.loads(Path('work/1492_lambda3_onezero_F0_finite_simplified.json').read_text());a,b,c=[e_univ(s.sympify(rec[q],locals={'ell':l}))for q in('a','b','c')];sd=64*(L-1)**2*(L+1)**9*(L*L+1)**3*(3*L*L+4*L+3)*W;T=(-b+sd)/(2*a);assert not(a*T*T+b*T+c);print('NATIVE_T',s.factor(K.to_sympy(T)),flush=True);D=build_model(False,'simple3_lambda3');v=D['symbols'];odd={2,3,4,5,7,8,9,10,13};loc=dict(zip(map(str,v),v));loc.update({'ell':l,'z':z});values={0:K.zero,1:K.one,6:K.one}
for key,text in rec['coordinates'].items():
 idx=int(key[1:]);expr=s.sympify(text,locals=loc);expr=s.cancel(expr/z)if idx in odd else expr;num,den=expr.as_numer_denom();assert not den.has(z);pp=s.Poly(num,z);out=K.zero
 for (j,),co in pp.terms():
  assert j%2==0;out+=e_univ(co/den)*T**(j//2)
 values[idx]=out
 print('NATIVE_COORD',idx,flush=True)
atlas=json.loads(Path('work/1428_lambda3_onezero_rankone_cross_atlas_report.json').read_text())['cases'][0];r=s.Symbol('r');loc['r']=r;Vfree=[v[j]for j in(8,9,10,13)];SR,*_=ring(Vfree,s.QQ.frac_field(l))
for key,text in atlas['solutions'].items():
 pp=SR.from_expr(s.sympify(text,locals=loc).subs(r,1));out=K.zero
 for mon,co in pp.terms():
  term=e_univ(SR.domain.to_sympy(co))
  for var,e in zip(Vfree,mon):
   if e:term*=values[int(str(var)[1:])]**e
  out+=term
 values[int(key[1:])]=out
RC,*_=ring(list(v),s.QQ_I)
def evaluate(poly,parity):
 out=K.zero
 for mon,co in poly.terms():
  degree=sum(mon[q]for q in odd);assert degree%2==parity;term=K.from_sympy(RC.domain.to_sympy(co))*T**((degree-parity)//2)
  for j,e in enumerate(mon):
   if e:term*=values[j]**e
  out+=term
 return out
assert not(T*evaluate(RC.from_expr(D['pfaffian'].as_expr()),1)-K.one);data=json.loads(Path('work/1473_lambda3_onezero_F0_finite_generic_data.json').read_text());fv=[loc[q]for q in data['free']];S,*_=ring(fv,s.QQ.frac_field(l));checks=0
for text in data['constraints']:
 pp=S.from_expr(s.sympify(text,locals=loc));out=K.zero
 if not pp:continue
 parity=max(sum(mon[k]for k,var in enumerate(fv)if int(str(var)[1:])in odd)for mon in pp.monoms())%2
 for mon,co in pp.terms():
  degree=sum(mon[k]for k,var in enumerate(fv)if int(str(var)[1:])in odd);assert degree%2==parity;term=e_univ(S.domain.to_sympy(co))*T**((degree-parity)//2)
  for var,e in zip(fv,mon):
   if e:term*=values[int(str(var)[1:])]**e
  out+=term
 assert not out;checks+=1
print('NATIVE_ALL_Q_P_PASS',checks,flush=True);RR=D['frame']*D['matrix'][:,:6];rows=[]
for col in range(6):
 row=[]
 for word in range(16):
  count=int(word//4==3)+int(word%4==3);cp=int(col>=3);parity=(count+cp)%2;row.append(evaluate(RC.from_expr(s.expand(RR[word,col])),parity)*T**((parity-count-cp)//2))
 rows.append(row)
rels=[[(word//4,word%4,co)for word,co in enumerate(row)if co]for row in rows];dims,stages=hilbert(rels,K,5);print('F0_FINITE_GENERIC_NATIVE_HILBERT',dims,flush=True);Path('work/1500_lambda3_onezero_F0_finite_generic_hilbert_report.json').write_text(json.dumps({'scope':'ExactQQI(u),fullQandPverified,original6relationcolumns,noRREFpoles;specialparametercoveragepending','ell':str(K.to_sympy(L)),'w':str(K.to_sympy(W)),'T':str(s.factor(K.to_sympy(T))),'values_over_z_for_odd':{str(v[j]):str(s.factor(K.to_sympy(value)))for j,value in values.items()},'relations':[[str(K.to_sympy(co))for co in row]for row in rows],'H_A':dims,'stages':stages},indent=2)+'\n')
