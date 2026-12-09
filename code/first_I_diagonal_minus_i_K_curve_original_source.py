"""Remaining linear-marker K curve over the quadratic field QQ(i)(u,d).

d2=t4-4t2+36, n=(4-t2+d)/2; t=u+1/u. Source100degree/
40000bit/100000terms/1mproducts;120s/600s/2GiB unchanged.
"""
import functools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B=Field(sp.Symbol('u'));a=B(B.parameters[0]);t0=a+1/a;disc=t0**4-4*t0*t0+36;F=NativeQuadraticFunctionField(B,disc);z,o=F.zero,F.one;u=F(a);t=F(t0);n=(F(4)-t*t+F.generator)/2;assert(n-1)*t*t+(n-5)*(n+1)==0
 num={int(m[0]):v for m,v in disc.real.to_dict().items()};p=fmpq_poly([num.get(j,0)for j in range(max(num)+1)]);assert p.degree()==8 and p.gcd(p.derivative()).degree()==0
 r=json.load(open(ROOT/'work/first_I_diagonal_minus_i_parent_linear_marker_unsplit_fifteenQ.json'));args=[n,u]
 @functools.cache
 def power(j,e):return args[j]**e
 def pol(row):return sum((F(str(c))*power(0,int(m[0]))*power(1,int(m[1]))for m,c in row),z)
 @functools.cache
 def dec(txt):
  c=json.loads(txt);return(pol(c['real'])+F(B('I'))*pol(c['imag']))/pol(c['den'])
 Q=[[[m,encode(dec(json.dumps(c,sort_keys=True)))]for m,c in row]for row in r['Q']];P=[[m,encode(dec(json.dumps(c,sort_keys=True)))]for m,c in r['actual_main_P']];out={'status':'EXACT_ORIGINAL15Q_AND_MAIN_P_ON_REMAINING_K_QUADRATIC_FUNCTION_FIELD','parameters':['u'],'base_square':encode(disc),'n':encode(n),'u':encode(u),'t':encode(t),'square_numerator_squarefree_degree8_exact':True,'K_equation_exact_zero':True,'Q':Q,'actual_main_P':P,'native_max_degree':B.max_degrees,'native_products':B.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_minus_i_K_curve_original_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'native',B.max_degrees,'products',B.multiplications,flush=True);return out


if __name__=='__main__':run()
