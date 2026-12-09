"""Actual original15Q/P on rational parameter-pole curves, exact QQ(z).

Source coordinates100degree/40000bit/100000terms/1mproducts unchanged.
Scalar weights separately1600;120s/600s/2GiB. No finite guide is proof.
"""
import functools,json,resource,signal,time,sys
import sympy as sp
from flint import fmpq,fmpq_poly
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run(curve='linear_L'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));K=Field(sp.Symbol('z'));a=K(K.parameters[0]);zero=K.zero;one=K.one;t=a+1/a
 if curve=='linear_L':branch='linear';u=a;n=t*t-1;h=one
 elif curve=='linear_A':branch='linear';u=a;n=t*t/(t*t-2);h=one
 elif curve=='quadratic_Mplus':branch='quadratic';u=a;h=1/a;n=1+h+1/h
 elif curve=='quadratic_Mminus':branch='quadratic';u=a;h=-1/a;n=1+h+1/h
 elif curve=='quadratic_L':branch='quadratic';u=a;h=1/(a*a);n=1+h+1/h
 else:assert curve=='quadratic_N';branch='quadratic';h=a*a;u=1/(a**3);n=1+h+1/h;t=u+1/u
 if curve in['linear_L','quadratic_L']:assert n+1-t*t==0
 elif curve=='linear_A':assert(n-1)*t*t-2*n==0 and t*t-2
 elif curve=='quadratic_Mplus':assert h*u-1==0 and n-1-t==0
 elif curve=='quadratic_Mminus':assert h*u+1==0 and n-1+t==0
 else:assert h**3*u*u-1==0 and 1/(h*u)==a
 def reciprocal(c):
  def p(q):return sum((K(str(v))*(1/a)**int(m[0])for m,v in q.to_dict().items()),zero)
  return(p(c.real)+K('I')*p(c.imag))/p(c.den)
 assert reciprocal(n)==n and reciprocal(t)==t and reciprocal(h)==1/h and reciprocal(u)==1/u
 args=(n,u)if branch=='linear'else(h,u);r=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_unsplit_fifteenQ.json'))
 @functools.cache
 def power(j,e):return args[j]**e
 def pol(pp):return sum((K(v)*__import__('functools').reduce(lambda x,y:x*y,(power(j,int(e))for j,e in enumerate(m)),one)for m,v in pp),zero)
 @functools.cache
 def dec(txt):
  q=json.loads(txt);return(pol(q['real'])+K('I')*pol(q['imag']))/pol(q['den'])
 Q=[[[m,encode(dec(json.dumps(c,sort_keys=True)))]for m,c in row]for row in r['Q']];P=[[m,encode(dec(json.dumps(c,sort_keys=True)))]for m,c in r['actual_main_P']]
 def poly(q):
  dd={int(m[0]):v for m,v in q.to_dict().items()};return fmpq_poly([dd.get(i,0)for i in range(max(dd,default=-1)+1)])
 U=fmpq_poly([1]);base=[n+1,n,n-1,n-3,t,t*t-4,u]
 if branch=='quadratic':base.append(h)
 for q in base:
  assert not q.imag and q;U*=poly(q.real)*poly(q.den)
 U=U//U.gcd(U.derivative());U/=U.leading_coefficient()
 for row in Q+[P]:
  for m,c in row:
   assert not c['imag'];d=poly(K.context.from_dict({tuple(m):fmpq(v)for m,v in c['den']}));sf=d//d.gcd(d.derivative());assert(sf//sf.gcd(U)).degree()<=0
 out={'status':'EXACT_ORIGINAL15Q_AND_MAIN_P_ON_RATIONAL_PARAMETER_POLE_CURVE','curve':curve,'branch':branch,'parameters':['z'],'n':encode(n),'t':encode(t),'h':encode(h),'u':encode(u),'Q':Q,'actual_main_P':P,'allowed_unit_polynomial':list(map(str,U.coeffs())),'actual_pole_equation_and_parameter_inverse_exact':True,'actual_J_reciprocity_z_inverse_exact':True,'all_source_denominators_supported_on_actual_base_units':True,'native_max_degrees':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/f'work/first_I_diagonal_minus_i_marker_curve_{curve}_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],curve,'seconds',time.monotonic()-st,'native',K.max_degrees,flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'linear_L')
