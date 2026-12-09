"""Parity descent and unit-denominator clearing for final B parameter curve.

Actual phase substitution x0=u*y0,x3=u*y3; all15Q and P have single
u-parity. Source100/40000bit,integer24000/40000bit,100000terms/1mproducts;
120s/600s/2GiB. Contents are never divided without a unit audit.
"""
import json,resource,signal,time
import sympy as sp
from flint import fmpq
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.load(open(ROOT/'work/first_I_diagonal_minus_i_parent_quadratic_marker_unsplit_fifteenQ.json'));K=Field(*sp.symbols('h u'));B=Field(*sp.symbols('h s'));h,u=map(K,K.parameters);z=K.zero;par=[1,0,0,1,0,0]
 def dec(q):
  p=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(q['real']),p(q['imag']),p(q['den'])))
 def even(p):
  assert all(m[1]%2==0 for m in p.to_dict());return B.context.from_dict({(m[0],m[1]//2):v for m,v in p.to_dict().items()})
 polys=[];records=[];allowed={'h','h - 1','h + 1','h^2 + h + 1','h^2 + 1','s','s - 1','s + 1'}
 for label,row in enumerate(r['Q']+[r['actual_main_P']]):
  q={tuple(m):dec(c)*u**sum(a*b for a,b in zip(m,par))for m,c in row};eps=set()
  for m,c in q.items():
   assert not c.imag;pn={mm[1]%2 for mm in c.real.to_dict()};pd={mm[1]%2 for mm in c.den.to_dict()};assert len(pn)==len(pd)==1;eps.add((pn.pop()-pd.pop())%2)
  assert len(eps)==1;epsilon=int(eps.pop());qq={}
  for m,c in q.items():
   c=c/u**epsilon;qq[m]=B(GaussianMultivariateFraction(B.native,even(c.real),even(c.imag),even(c.den)))
  D=B.context.constant(1)
  for c in qq.values():
   D*=c.den//D.gcd(c.den);assert all(a<=24000 for a in D.degrees())and len(D.to_dict())<=100000;assert all(abs(int(v.numerator)).bit_length()<=40000 and int(v.denominator).bit_length()<=40000 for v in D.to_dict().values())
  fs=[(str(p/p.leading_coefficient()),int(e))for p,e in D.factor()[1]];assert {p for p,e in fs}<=allowed
  out={m:B(GaussianMultivariateFraction(B.native,c.real*(D//c.den),B.context.constant(0),B.context.constant(1)))for m,c in qq.items()};G=B.context.constant(0)
  for c in out.values():G=G.gcd(c.real)
  UG=B.context.constant(1);ugs=[]
  for f,e in G.factor()[1]:
   if str(f/f.leading_coefficient())in allowed:UG*=f**int(e);ugs.append((str(f/f.leading_coefficient()),int(e)))
  out={m:B(GaussianMultivariateFraction(B.native,c.real//UG,B.context.constant(0),B.context.constant(1)))for m,c in out.items()};mult=B(GaussianMultivariateFraction(B.native,D,B.context.constant(0),UG));assert all(out[m]==qq[m]*mult for m in out);polys.append([[list(m),encode(c)]for m,c in sorted(out.items())]);records.append({'label':label if label<15 else'P','single_parity':epsilon,'actual_unit_multiplier':encode(mult),'actual_denominator_clearing_factorization':fs,'actual_audited_unit_content_removed':ugs})
 report={'status':'EXACT_ORIGINAL15Q_AND_P_PARITY_DESCENT_WITH_ONLY_BASE_UNIT_POLYNOMIAL_MULTIPLIERS','parameters':['h','s'],'actual_phase_substitution_x_from_y':['u*y0','y1','y2','u*y3','y4','y5'],'s':'u^2','Q':polys[:15],'actual_main_P':polys[15],'unit_polynomial_clearing_records':records,'only_explicitly_audited_base_unit_coefficient_contents_divided':True,'native_h_u_max_degree':K.max_degrees,'native_h_s_max_degree':B.max_degrees,'native_products':K.multiplications+B.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_minus_i_B_curve_even_polynomial_source.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-st,'h/u',K.max_degrees,'h/s',B.max_degrees,flush=True);return report


if __name__=='__main__':run()
