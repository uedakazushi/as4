"""Positive Pf=P*linear consequences at the remaining Bpoint parent.

No Q or AS assumption beyond mainPunit for the linear implication.
Native100degree/40000bit/100000terms/1mproducts;120s/600s/2GiB.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));K=Field(*sp.symbols('n s'));z,o=K.zero,K.one;r=json.load(open(ROOT/'work/first_I_diagonal_minus_i_parent_Bpoint_support_kernel.json'))
 def dec(q):
  p=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(q['real']),p(q['imag']),p(q['den'])))
 pol=lambda a:{tuple(m):dec(q)for m,q in a};P=pol(r['actual_main_P']);Pf=list(map(pol,r['actual_SchurPf8']));assert P;head=max(P);hc=P[head]
 def add(a,b,c=o):
  out=dict(a)
  for m,q in b.items():out[m]=out.get(m,z)+c*q
  return{m:q for m,q in out.items()if q}
 def shift(q,mm):return{tuple(a+b for a,b in zip(m,mm)):v for m,v in q.items()}
 factors=[];ix=[]
 for j,pf in enumerate(Pf):
  q=dict(pf);qq={};rem={}
  while q:
   m=max(q);co=q[m]
   if all(a<=b for a,b in zip(head,m)):
    mm=tuple(b-a for a,b in zip(head,m));c=co/hc;qq[mm]=qq.get(mm,z)+c;q=add(q,shift(P,mm),-c)
   else:rem[m]=co;del q[m]
  if not rem and qq:
   check={}
   for m,c in qq.items():check=add(check,shift(P,m),c)
   assert check==pf and all(sum(m)==1 for m in qq);factors.append(qq);ix.append(j)
 p=1009
 def ev(q):
  f=lambda a:sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*pow(2,int(m[0]),p)*pow(3,int(m[1]),p)for m,v in a.to_dict().items())%p
  return(f(q.real)+469*f(q.imag))*pow(f(q.den),-1,p)%p
 units=[tuple(int(i==j)for i in range(6))for j in range(6)];rows=[[q.get(m,z)for m in units]for q in factors];rank=int(nmod_mat([[ev(c)for c in row]for row in rows],p).rank())if rows else 0;out={'status':'EXACT_BPOINT_ORIGINAL_SCHUR_PF_OVER_P_LINEAR_FACTOR_PROFILE_NO_AS_EXCLUSION','all_Pf_divisible_by_P_indices':ix,'Pf_over_P_linear_forms':[[[list(m),encode(c)]for m,c in sorted(q.items())]for q in factors],'finite_rank_of_linear_factors_at_2_3':rank,'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_minus_i_Bpoint_Pf_linear_reduction.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'Pf_indices',ix,'finite_rank',rank,'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run()
