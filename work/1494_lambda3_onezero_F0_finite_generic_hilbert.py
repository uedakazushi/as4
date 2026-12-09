import json,sys,time,sympy as s
from pathlib import Path
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
from exact_gaussian_rational_function import GaussianRationalFunctionField
u,l,z,w=s.symbols('u ell z w');K=s.QQ_I.frac_field(u);F=GaussianRationalFunctionField(u);rec=json.loads(Path('work/1492_lambda3_onezero_F0_finite_simplified.json').read_text());lf=(u*u-4*u+2)/(u*u-2);wf=s.cancel(2+u*(lf-1));assert not s.cancel(wf*wf-2*(lf*lf+1));a,b,c=[s.sympify(rec[q],locals={'ell':l})for q in('a','b','c')];sd=64*(l-1)**2*(l+1)**9*(l*l+1)**3*(3*l*l+4*l+3)*w;texpr=s.cancel((-b+sd)/(2*a));T=K.from_sympy(s.cancel(texpr.subs({l:lf,w:wf},simultaneous=True)));assert not(K.from_sympy(a.subs(l,lf))*T*T+K.from_sympy(b.subs(l,lf))*T+K.from_sympy(c.subs(l,lf)));print('T_SQUARED',s.factor(K.to_sympy(T)),flush=True)
D=build_model(False,'simple3_lambda3');v=D['symbols'];odd={2,3,4,5,7,8,9,10,13};loc=dict(zip(map(str,v),v));loc.update({'ell':l,'z':z});values={0:K.zero,1:K.one,6:K.one}
for key,text in rec['coordinates'].items():
 idx=int(key[1:]);expr=s.sympify(text,locals=loc);expr=s.cancel(expr/z)if idx in odd else expr;pp=s.Poly(expr.as_numer_denom()[0],z);den=expr.as_numer_denom()[1];assert not den.has(z);out=K.zero
 for (j,),co in pp.terms():
  assert j%2==0;out+=K.from_sympy(s.cancel((co/den).subs(l,lf)))*T**(j//2)
 values[idx]=out
atlas=json.loads(Path('work/1428_lambda3_onezero_rankone_cross_atlas_report.json').read_text())['cases'][0];amap={v[j]:K.to_sympy(values[j])for j in(8,9,10,13)};r=s.Symbol('r');loc['r']=r
for key,text in atlas['solutions'].items():values[int(key[1:])]=K.from_sympy(s.cancel(s.sympify(text,locals=loc).subs({r:1,l:lf},simultaneous=True).subs(amap,simultaneous=True)))
print('ALL_COORDINATES_READY',flush=True);RC,*_=ring(list(v),s.QQ_I)
def evaluate(poly,parity):
 out=K.zero
 for mon,co in poly.terms():
  degree=sum(mon[q]for q in odd);assert degree%2==parity;term=K.convert(co,s.QQ_I)*T**((degree-parity)//2)
  for j,e in enumerate(mon):
   if e:term*=values[j]**e
  out+=term
 return out
assert not(T*evaluate(RC.from_expr(D['pfaffian'].as_expr()),1)-K.one)
data=json.loads(Path('work/1473_lambda3_onezero_F0_finite_generic_data.json').read_text());fv=[loc[q]for q in data['free']];S,*_=ring(fv,s.QQ.frac_field(l));checks=0
for text in data['constraints']:
 pp=S.from_expr(s.sympify(text,locals=loc));out=K.zero
 if not pp:continue
 parity=max(sum(mon[k]for k,var in enumerate(fv)if int(str(var)[1:])in odd)for mon in pp.monoms())%2
 for mon,co in pp.terms():
  degree=sum(mon[k]for k,var in enumerate(fv)if int(str(var)[1:])in odd);assert degree%2==parity;term=K.from_sympy(s.cancel(S.domain.to_sympy(co).subs(l,lf)))*T**((degree-parity)//2)
  for var,e in zip(fv,mon):
   if e:term*=values[int(str(var)[1:])]**e
  out+=term
 assert not out;checks+=1
print('ALL_Q_AND_P_INVERSE_PASS',checks,flush=True);RR=D['frame']*D['matrix'][:,:6];rows=[]
for word in range(16):
 count=int(word//4==3)+int(word%4==3);row=[]
 for col in range(6):
  cp=int(col>=3);parity=(count+cp)%2;row.append(evaluate(RC.from_expr(s.expand(RR[word,col])),parity)*T**((parity-count-cp)//2))
 rows.append(row)
RR,piv=DM(rows,(16,6),K).transpose().rref();assert len(piv)==6;raw=[[str(K.to_sympy(co))for co in row]for row in RR.to_list()];nr=[[F.from_sympy(s.sympify(text,locals={'u':u}))for text in row]for row in raw];rels=[[(word//4,word%4,co)for word,co in enumerate(row)if co]for row in nr];dims,stages=hilbert(rels,F,6);print('F0_FINITE_GENERIC_HILBERT',dims,flush=True);Path('work/1494_lambda3_onezero_F0_finite_generic_hilbert_report.json').write_text(json.dumps({'scope':'ExactQQI(u)rationalconicparametrization;allQandphysicalPinversechecked;exceptionalparametersnotyetcovered','ell':str(lf),'w':str(wf),'T':str(s.factor(K.to_sympy(T))),'values_over_z_for_odd':{str(v[j]):str(s.factor(K.to_sympy(value)))for j,value in values.items()},'relations':raw,'H_A':dims,'stages':stages},indent=2)+'\n')
