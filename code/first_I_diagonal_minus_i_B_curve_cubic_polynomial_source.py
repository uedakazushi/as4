"""Unit-cleared actual original Q/P in the B cubic algebra over QQ(i)(h).

No s-dependent inversion: polynomial sources are reduced by the monic
B relation. Its leading h-polynomial is an explicit chart denominator.
Native100degree/40000bit/100000terms/1mproducts;120s/600s/2GiB.
"""
import functools,json,resource,signal,time
import sympy as sp
from first_I_diagonal_bounded_gaussian import Field
from first_I_diagonal_L_zero_remaining_cubic_tensor import Algebra
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B=Field(sp.Symbol('h'));h=B(B.parameters[0]);qr=[h**3-h*h-h-1,h**5+3*h**3-h*h+3,-3*h**6+h**4-3*h**3-h,h**6+h**5+h**4-h**3];E=Algebra(B,[c/qr[-1]for c in qr]);s=E.generator;z,o=E.zero,E.one;r=json.load(open(ROOT/'work/first_I_diagonal_minus_i_B_curve_even_polynomial_source.json'))
 assert sum((E(c)*s**j for j,c in enumerate(qr)),z)==z
 @functools.cache
 def power(j,e):return E(h**e)if j==0 else s**e
 @functools.cache
 def dec(txt):
  c=json.loads(txt);assert not c['imag']and c['den']==[[[0,0],'1']];return sum((E(B(v))*power(0,int(m[0]))*power(1,int(m[1]))for m,v in c['real']),z)
 Q=[[[m,[encode(v)for v in dec(json.dumps(c,sort_keys=True)).values]]for m,c in row]for row in r['Q']];P=[[m,[encode(v)for v in dec(json.dumps(c,sort_keys=True)).values]]for m,c in r['actual_main_P']];out={'status':'EXACT_UNIT_CLEARED_ORIGINAL15Q_AND_P_IN_REMAINING_B_CUBIC_ALGEBRA','parameters':['h'],'actual_B_cubic_raw_coefficients':[encode(c)for c in qr],'actual_monic_cubic':[encode(c)for c in E.q],'Q':Q,'actual_main_P':P,'source_unit_clearing_records':r['unit_polynomial_clearing_records'],'actual_monic_chart_leading_factor':'h^3*(h^3+h^2+h-1)','native_max_degree':B.max_degrees,'native_products':B.multiplications,'algebra_products':E.products,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_minus_i_B_curve_cubic_polynomial_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'native',B.max_degrees,'products',B.multiplications,E.products,flush=True);return out


if __name__=='__main__':run()
