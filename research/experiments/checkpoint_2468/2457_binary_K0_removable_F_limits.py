"""Exact limits of the old v11 gauge at K0=0; no necessity/AS conclusion."""
import sys,json,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
start=time.monotonic();K=s.QQ.algebraic_field(s.sqrt(209),s.I*s.sqrt(86));tt=K.from_sympy((3*s.sqrt(209)+2*s.I*s.sqrt(86))/25);eta0=K.from_sympy((-33*s.sqrt(209)+378*s.I*s.sqrt(86))/625);rsplit=K.from_sympy(s.Rational(39,746)+3*s.I*s.sqrt(17974)/1492);t,uu=s.symbols('t uu');T=t*t;A=T*T-25*T+36;B=T*T-23*T+40;K0=625*T*T-3074*T+7921;Delta=(T-4)*(4*T-7);Sm=(T-4)*(T*T-8*T+10+4*t*(T-8)*uu)/(2*A);data=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_text());memo={}
class Adapter:
 zero=K.zero;one=K.one
 def __call__(self,v):return v if isinstance(v,type(K.one))else K.convert(v)
def ev(q):
 q=s.cancel(q);key=str(q)
 if key not in memo:
  num,den=q.as_numer_denom()
  def pp(q):return sum((K.convert(c)*tt**int(m[0])for m,c in s.Poly(q,t,domain=s.QQ).terms()),K.zero)
  nn,dd=pp(num),pp(den);assert dd,('Zero denominator',q);memo[key]=nn/dd
 return memo[key]
def coefficients(label,old=False):
 cs=data['old_coefficients'if old else'natural_coefficients'][label];odd=label in ['v0','v7','v5Z','v10Z'];parity=[1,0,1,0]if odd else[0,1,0,1];TS=s.Symbol('T');return[s.cancel(s.sympify(c,locals={'T':TS}).subs(TS,T)*t**e)for c,e in zip(cs,parity)]
results=[]
for esign in [1,-1]:
 eta=esign*eta0;mu=(-tt*ev(B)+6*eta)/(4*ev(A));etap=ev(s.diff(Delta,t))/(2*eta);mup=(-ev(B)-tt*ev(s.diff(B,t))+6*etap)/(4*ev(A))-mu*ev(s.diff(A,t))/ev(A);S=ev((T-4)*(T*T-8*T+10)/(2*A))+ev(2*t*(T-4)*(T-8)/A)*mu;Sp=ev(s.diff((T-4)*(T*T-8*T+10)/(2*A),t))+ev(s.diff(2*t*(T-4)*(T-8)/A,t))*mu+ev(2*t*(T-4)*(T-8)/A)*mup
 roots=[None]if esign==1 else[rsplit,-rsplit]
 for root in roots:
  E=NativeQuadraticFunctionField(Adapter(),S)if root is None else Adapter();rr=E.generator if root is None else root;mm=E(mu);rp=E(Sp)/(2*rr);basis=[E.one,mm,rr,mm*rr];db=[E.zero,E(mup),rp,E(mup)*rr+mm*rp]
  def evaluate(label):return sum((E(ev(c))*b for c,b in zip(coefficients(label),basis)),E.zero)
  ff=evaluate('Z3scaled');Gs={j:evaluate('v'+str(j)+'Z')for j in [3,5,6,10]};Fs={};all_removable=True
  for j in [0,4,7]:
   cc=[s.cancel(K0*c)for c in coefficients('v'+str(j),True)];H=sum((E(ev(c))*b for c,b in zip(cc,basis)),E.zero)
   if H:all_removable=False;continue
   derivative=sum((E(ev(s.diff(c,t)))*b+E(ev(c))*bb for c,b,bb in zip(cc,basis,db)),E.zero);Fs[j]=derivative/E(ev(s.diff(K0,t)))
  def enc(co):
   if isinstance(co,NativeQuadraticFraction):return {'a':[str(a)for a in co.a.to_list()],'b':[str(a)for a in co.b.to_list()]}
   return {'a':[str(a)for a in co.to_list()]}
  rec={'eta_sign':esign,'r':'quadratic_generator'if root is None else str(K.to_sympy(root)),'r_square':[str(a)for a in S.to_list()],'F_limits_all_removable':all_removable,'F_limits':{str(j):enc(co)for j,co in Fs.items()},'G_values':{str(j):enc(co)for j,co in Gs.items()},'f':enc(ff),'f_nonzero':bool(ff)};results.append(rec);print('K0_EXACT_REMOVABLE_F_LIMITS',esign,rec['r'],'REMOVABLE',all_removable,'FCOUNT',len(Fs),'F_NONZERO',bool(ff),'SECONDS',time.monotonic()-start,flush=True)
report={'scope':'ExactrationalfunctionlimitsbyH=K0F,H0=0,Hprime/K0prime. These constructcandidatecoefficients only; originalPf/necessities/ASnotyetchecked.','basefield':'QQ(sqrt209,i sqrt86),degree4;otheretaquadraticrdegree8','primitive':str(K.ext.as_expr()),'results':results,'seconds':time.monotonic()-start};Path('work/2457_binary_K0_removable_F_limits.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS K0_EXACT_GAUGE_LIMITS_ONLY',time.monotonic()-start,flush=True)
