"""Original15Q and actual P in four physical tensor phases, common clearing.

All original phases/CSS are scaled by one explicit parameter polynomialD.
Coverage remains conditional on D and the actual rank minor; no pole is
discarded. Native/source100/40000bit;integer24000/40000bit;100000terms/
1mproducts;120s per meaningful stage/600s total/2GiB.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_generic_parent_regular_tensor_source.json'));r=json.load(open(ROOT/'work/first_I_diagonal_generic_parent_four_tensor_kernel.json'));K=Field(*map(sp.Symbol,r['parameters']));C=K.context;zero,one=K.zero,K.one;n,u,A,CC,k=map(K,K.parameters);ppz,ppo=C.constant(0),C.constant(1);products=0
 def dec(q):
  p=lambda a:C.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(q['real']),p(q['imag']),p(q['den'])))
 B=[[dec(c)for c in row]for row in r['actual_C_phase_from_four_tensor_coefficients']];Cb=[[[dec(c)for c in row]for row in cb]for cb in s['actual_C_basis']];T=[[dec(c)for c in row]for row in s['original_phase_from_actual_C_phase']];raw=[[sum((T[i][j]*B[j][h]for j in range(12)if T[i][j]and B[j][h]),zero)for h in range(4)]for i in range(12)];CSS=[[[sum((cb[a][b]*B[j][h]for j,cb in enumerate(Cb)if cb[a][b]and B[j][h]),zero)for h in range(4)]for b in range(6)]for a in range(6)]
 def bound(p):
  dd=p.to_dict();assert len(dd)<=100000 and all(a<=24000 for a in p.degrees());assert all(abs(int(v.numerator)).bit_length()<=40000 and int(v.denominator).bit_length()<=40000 for v in dd.values());return p
 def mul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 D=ppo
 for row in raw+[q for rr in CSS for q in rr]:
  for c in row:
   assert not c.imag;D=mul(D,c.den//D.gcd(c.den))
 def clear(c):
  p=mul(c.real,D//c.den);K.bound(GaussianMultivariateFraction(K.native,p,ppz,ppo));return p
 rn=[[clear(c)for c in row]for row in raw];cn=[[[clear(c)for c in row]for row in rr]for rr in CSS];mons=[tuple(int(i==j)for i in range(4))for j in range(4)];cs=[[{m:c for m,c in zip(mons,row)if c}for row in rr]for rr in cn]
 def add(a,b,c=ppo):
  out=dict(a)
  for m,v in b.items():out[m]=bound(out.get(m,ppz)+mul(c,v))
  return{m:v for m,v in out.items()if v}
 def pmul(a,b):
  out={}
  for m,c in a.items():
   for nn,d in b.items():
    loc=tuple(a+b for a,b in zip(m,nn));out[loc]=bound(out.get(loc,ppz)+mul(c,d))
  return{m:v for m,v in out.items()if v}
 @functools.cache
 def pf(ix):
  if not ix:return{(0,)*4:ppo}
  out={}
  for j in range(1,len(ix)):out=add(out,pmul(cs[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),C.constant((-1)**(j+1)))
  return out
 P=pf(tuple(range(6)));print('GENERAL_PARENT_ACTUAL_POLYNOMIAL_P','terms',len(P),'seconds',time.monotonic()-st,flush=True);qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));texts=qd['known_six_quadrics']+[a['quadric']for a in qd['records']]+[qd['reflected_quadric']];Q=[];powers=[];np,up=C.gens()[:2]
 @functools.cache
 def product(a,b):return pmul({m:c for m,c in zip(mons,rn[a])if c},{m:c for m,c in zip(mons,rn[b])if c})
 for index,text in enumerate(texts):
  signal.alarm(120);data=fmpq_mpoly(text,qc).to_dict();power=max(int(m[14])for m in data);out={}
  for m,c in data.items():
   aa,bb=[j for j,e in enumerate(m[:12])for unused in range(int(e))];param=bound(C.constant(c)*np**int(m[12]+m[13])*(up*up+1)**int(m[14])*up**(power-int(m[14])));out=add(out,product(min(aa,bb),max(aa,bb)),param)
  Q.append(out);powers.append(power);print('GENERAL_PARENT_ORIGINAL_POLYNOMIAL_Q',index,'terms',len(out),'seconds',time.monotonic()-st,'products',products,flush=True);assert time.monotonic()-st<600
 def encpoly(p):
  K.bound(GaussianMultivariateFraction(K.native,p,ppz,ppo));return encode(K(GaussianMultivariateFraction(K.native,p,ppz,ppo)))
 out={'status':'EXACT_ORIGINAL15Q_AND_MAIN_P_IN_GENERAL_PARENT_FOUR_TENSOR_PHASES_ON_EXPLICIT_COMMON_CLEARING_OPEN','parameters':r['parameters'],'actual_common_phase_CSS_clearing_polynomial':encpoly(D),'actual_common_clearing_factors':[(str(p/p.leading_coefficient()),int(e))for p,e in D.factor()[1]],'Q':[[[list(m),encpoly(c)]for m,c in sorted(q.items())]for q in Q],'actual_main_P':[[list(m),encpoly(c)]for m,c in sorted(P.items())],'actual_original_Q_multiplier':'D^2*u^rowpower','actual_original_Q_multiplier_u_powers':powers,'actual_original_P_multiplier':'D^3','source_coverage_warning':'Requires the actual parent rank8 minor and D unit;closed exceptional parent/ratio loci are NOT excluded here.','native_max_degree':K.max_degrees,'native_products':K.multiplications,'integer_products':products,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/first_I_diagonal_generic_parent_four_phase_polynomial_QP.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'native',K.max_degrees,'products',products,flush=True);return out


if __name__=='__main__':run()
