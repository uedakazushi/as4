"""Actual original15Q on the reciprocal-descended seven source.

Keep xi^2=t^2-4 and BOTH components until proven parity. No inference
from vanishing of a sum to independent component vanishing is allowed.
Native100/40000bit/100kterms/1mproducts;120s/600s/2GiB.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_n1_rational_descended_t_source.json'));K=Field(sp.Symbol('t'));t=K(K.parameters[0]);z,o=K.zero,K.one;Delta=t*t-4
 def dec(c):
  p=lambda row:K.context.from_dict({tuple(m):fmpq(v)for m,v in row});return K(GaussianMultivariateFraction(K.native,p(c['real']),p(c['imag']),p(c['den'])))
 raw=[[[dec(c)for c in co]for co in row]for row in s['actual_original_global_phase_even_odd_rows']]
 def mul(a,b):return(a[0]*b[0]+Delta*a[1]*b[1],a[0]*b[1]+a[1]*b[0])
 units=[tuple(int(i==j)for i in range(7))for j in range(7)];rows=[{m:co for m,co in zip(units,row)if any(co)}for row in raw]
 @functools.cache
 def product(a,b):
  out={}
  for m,c in rows[a].items():
   for n,d in rows[b].items():
    mm=tuple(a+b for a,b in zip(m,n));v=mul(c,d);old=out.get(mm,(z,z));out[mm]=(old[0]+v[0],old[1]+v[1])
  return out
 qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));texts=qd['known_six_quadrics']+[a['quadric']for a in qd['records']]+[qd['reflected_quadric']];Q=[]
 for index,text in enumerate(texts):
  out={}
  for m,c in fmpq_mpoly(text,ctx).to_dict().items():
   a,b=[j for j,e in enumerate(m[:12])for unused in range(int(e))];co=K(c)*t**int(m[14])
   for mm,v in product(min(a,b),max(a,b)).items():
    old=out.get(mm,(z,z));out[mm]=(old[0]+co*v[0],old[1]+co*v[1])
  Q.append({m:v for m,v in out.items()if any(v)})
  print('N1_T_ORIGINAL_Q',index,'components',sum(bool(v[0])for v in Q[-1].values()),sum(bool(v[1])for v in Q[-1].values()),'seconds',time.monotonic()-st,flush=True)
 D=K.context.constant(1)
 for row in Q:
  for pair in row.values():
   for c in pair:assert not c.imag;D=D*(c.den//D.gcd(c.den))
 factors=[(str(f/f.leading_coefficient()),int(e))for f,e in D.factor()[1]];assert{f for f,e in factors}<={'t','t - 2','t + 2'}
 clear=lambda c:encode(K(GaussianMultivariateFraction(K.native,c.real*(D//c.den),K.native.polynomial_zero,K.native.polynomial_one)))
 out={'status':'EXACT_N1_RATIONAL_T_ORIGINAL15Q_WITH_BOTH_XI_COMPONENTS_RETAINED','parameters':['t'],'actual_original15Q_even_odd_coefficients':[[[list(m),[clear(c)for c in co]]for m,co in sorted(row.items())]for row in Q],'actual_common_clearing_D':str(D),'actual_common_D_factors':factors,'all_original15Q_xi_odd_parts_zero':all(not co[1]for row in Q for co in row.values()),'native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_n1_rational_t_original_fifteenQ.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'oddzero',out['all_original15Q_xi_odd_parts_zero'],'seconds',time.monotonic()-st,flush=True);return out

if __name__=='__main__':run()
