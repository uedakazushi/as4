import sys,json,time,runpy
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
start=time.monotonic();ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False});K=s.QQ.algebraic_field(s.I,s.sqrt(2),s.sqrt(3));ii=K.from_sympy(s.I);tt=K.from_sympy(s.sqrt(2)*(3+s.I)/2);T=tt*tt;eta0=K.from_sympy(3*s.sqrt(2)*(1+3*s.I)/2);assert T*T-8*T+25==K.zero and eta0*eta0==(T-4)*(4*T-7);x=s.Symbol('x');out=[]
def mapB(co):
 def ev(poly):return sum((K.convert(s.Rational(str(a)))*tt**int(m[0])for m,a in poly.to_dict().items()),K.zero)
 den=ev(co.den);assert den;return(ev(co.real)+ii*ev(co.imag))/den
for sign in [1,-1]:
 eta=sign*eta0
 def mapH(co):return mapB(co.a)+eta*mapB(co.b)
 S=mapH(ns['S']);fac=s.Poly(x*x-K.to_sympy(S),x,domain=K).factor_list();print('L0_R_SQUARE',sign,str(K.to_sympy(S)),[(str(q.as_expr()),e)for q,e in fac[1]],flush=True)
 roots=[]
 for q,e in fac[1]:
  if q.degree()==1:roots.append(-q.rep.to_list()[1]/q.rep.to_list()[0])
 for rr in roots:
  def mapF(co):return mapH(co.a)+rr*mapH(co.b)
  f=mapF(ns['f']);P=mapF(ns['P'].co[0]);g=mapF(ns['g']);print('L0_ORIGINAL_CONSTRUCTED_UNITS',sign,'r',str(K.to_sympy(rr)),'f',str(K.to_sympy(f)),'P',str(K.to_sympy(P)),'g',str(K.to_sympy(g)),flush=True);out.append({'eta_sign':sign,'r':str(K.to_sympy(rr)),'r_square':str(K.to_sympy(S)),'f':str(K.to_sympy(f)),'original_scaled_SS_P':str(K.to_sympy(P)),'g':str(K.to_sympy(g)),'f_nonzero':bool(f),'P_nonzero':bool(P)})
Path('work/2446_binary_L0_closed_field.json').write_text(json.dumps({'scope':'Exact field/unit preliminary checks only; no closed-fiber candidatecover or AS claim','field':'QQ(i,sqrt2,sqrt3)','cases':out,'seconds':time.monotonic()-start},indent=2)+'\n');print('L0_FIELD_PROBE_DONE',time.monotonic()-start,flush=True)
