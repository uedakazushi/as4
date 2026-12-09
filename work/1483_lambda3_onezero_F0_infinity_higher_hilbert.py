import json,sys,sympy as s
from pathlib import Path
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
K=s.QQ.algebraic_field(s.I,s.sqrt(2));t=s.Rational(-17,8)+s.Rational(3,2)*s.sqrt(2);T=K.from_sympy(t);h=-2*T-K.from_sympy(s.Rational(33,4));j=-(8*T+K.convert(35))/3;D=build_model(False,'simple3_lambda3');v=D['symbols'];odd={2,3,4,5,7,8,9,10,13};values={0:K.zero,1:K.one,6:K.one,2:K.zero,7:K.zero,3:2*h,4:-2*h-4*j,5:-h,8:2*h,9:2*h,10:h,13:j,11:K.convert(-2),12:K.convert(-2),14:K.zero};assert 64*T*T+272*T+K.one==K.zero
RC,*_=ring(list(v),s.QQ_I)
def evaluate(poly,parity):
 out=K.zero
 for mon,co in poly.terms():
  od=sum(mon[q]for q in odd);assert od%2==parity;term=K.from_sympy(poly.ring.domain.to_sympy(co))*T**((od-parity)//2)
  for idx,e in enumerate(mon):
   if e:term*=values[idx]**e
  out+=term
 return out
assert not(T*evaluate(RC.from_expr(D['pfaffian'].as_expr()),1)-K.one);data=json.loads(Path('work/1473_lambda3_onezero_F0_infinity_data.json').read_text());fv=[s.Symbol(q)for q in data['free']];S,*_=ring(fv,s.QQ);loc=dict(zip(map(str,v),v))
for q in data['constraints']:
 pp=S.from_expr(s.sympify(q,locals=loc));out=K.zero
 if not pp:continue
 parity=max(sum(mon[k]for k,var in enumerate(fv)if int(str(var)[1:])in odd)for mon in pp.monoms())%2
 for mon,co in pp.terms():
  od=sum(mon[k]for k,var in enumerate(fv)if int(str(var)[1:])in odd);assert od%2==parity;term=K.convert(co,s.QQ)*T**((od-parity)//2)
  for var,e in zip(fv,mon):
   if e:term*=values[int(str(var)[1:])]**e
  out+=term
 assert not out
RR=D['frame']*D['matrix'][:,:6];rows=[]
for word in range(16):
 count=int(word//4==3)+int(word%4==3);row=[]
 for col in range(6):
  colpar=int(col>=3);parity=(count+colpar)%2;row.append(evaluate(RC.from_expr(s.expand(RR[word,col])),parity)*T**((parity-count-colpar)//2))
 rows.append(row)
RR,piv=DM(rows,(16,6),K).transpose().rref();assert len(piv)==6;rels=[[(word//4,word%4,co)for word,co in enumerate(row)if co]for row in RR.to_list()];dims,stages=hilbert(rels,K,6);print('F0_INFINITY_HILBERT',dims,flush=True);Path('work/1483_lambda3_onezero_F0_infinity_hilbert_report.json').write_text(json.dumps({'scope':'AllfourzrootscoveredbydnegandQ(sqrt2)conjugation;QQexactrelations/Q/Pchecked','H_A':dims,'stages':stages,'z_squared_minpoly':'64*t^2+272*t+1'},indent=2)+'\n')
