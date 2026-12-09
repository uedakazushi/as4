import sys,json,time,sympy as s
from pathlib import Path
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
from exact_gaussian_rational_function import GaussianRationalFunctionField
sgn=int(sys.argv[1]);u=s.Symbol('u');K=s.QQ_I.frac_field(u);F=GaussianRationalFunctionField(u);k=u;t=sgn*(4*k*k+1);b=-t*(4*k*k+1)/(16*k**3);j=t/(4*k);h=k-j;V8=-1/(2*k);summ=2*b*j+4*j*j-4;diff=b*(V8-2*k);A=s.cancel((summ+diff)/2);B=s.cancel((summ-diff)/2);D=build_model(False,'simple3_lambda3');v=D['symbols'];values={0:K.zero,1:K.one,6:K.one,7:K.from_sympy(b),8:K.from_sympy(V8),9:K.from_sympy(2*k),10:K.from_sympy(h),13:K.from_sympy(j),11:K.from_sympy(A),12:K.from_sympy(B),14:K.from_sympy(t)};loc=dict(zip(map(str,v),v));rec=json.loads(Path('work/1489_lambda3_corner_F0_nonzero_data.json').read_text());amap={v[idx]:K.to_sympy(value)for idx,value in values.items()}
for key,text in rec['linear_solutions'].items():values[int(key[1:])]=K.from_sympy(s.cancel(s.sympify(text,locals=loc).subs(amap,simultaneous=True)))
RC,*_=ring(list(v),s.QQ_I)
def evaluate(p):
 out=K.zero
 for mon,co in p.terms():
  term=K.convert(co,s.QQ_I)
  for idx,e in enumerate(mon):
   if e:term*=values[idx]**e
  out+=term
 return out
for text in rec['constraints']:
 assert not evaluate(RC.from_expr(s.sympify(text,locals=loc)))
P=evaluate(RC.from_expr(D['pfaffian'].as_expr()));assert P;print('CORNER_ALL_Q_PASS',sgn,'P',s.factor(K.to_sympy(P)),flush=True);RR=D['frame']*D['matrix'][:,:6];rows=[[evaluate(RC.from_expr(s.expand(RR[word,col])))for col in range(6)]for word in range(16)];RR,piv=DM(rows,(16,6),K).transpose().rref();assert len(piv)==6;raw=[[str(K.to_sympy(co))for co in row]for row in RR.to_list()];nr=[[F.from_sympy(s.sympify(text,locals={'u':u}))for text in row]for row in raw];rels=[[(word//4,word%4,co)for word,co in enumerate(row)if co]for row in nr];dims,stages=hilbert(rels,F,6);print('F0_CORNER_GENERIC_HILBERT',sgn,dims,flush=True);Path('work/1495_lambda3_onezero_F0_corner_'+str(sgn)+'_hilbert_report.json').write_text(json.dumps({'scope':'QQI(u)tworationalcomponents;fullQchecked;allnecessarycoordinatespolynomiallocalizedatuand4u²+1','sign':sgn,'values':{str(v[j]):str(s.factor(K.to_sympy(value)))for j,value in values.items()},'P':str(s.factor(K.to_sympy(P))),'relations':raw,'H_A':dims,'stages':stages},indent=2)+'\n')
