"""Reduce actual P by Q and the three monic Pf/conic quotient quadrics."""
import json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_linear_parent_n_u_polynomial_source import NUArithmetic as Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();z,o=a.Z,a.O;x=json.load(open(ROOT/'work/linear_parent_plane_Pf_conic_quotients.json'));f=json.load(open(ROOT/'work/linear_parent_plane_quotient_quadric_frame.json'));assert f['unit_pivot_rank']==3;mons=list(map(tuple,f['phase2_monomials']))
 def decode(row):return{tuple(m):a.decode(v)for m,v in row}
 def encode(A):return[[list(m),a.encode(v)]for m,v in sorted(A.items())]
 def add(A,B):
  out=dict(A)
  for m,v in B.items():out[m]=a.add(out.get(m,z),v)
  return{m:v for m,v in out.items()if v[0]}
 def mul(A,B):
  out={}
  for m,v in A.items():
   for n,w in B.items():k=tuple(i+j for i,j in zip(m,n));out[k]=a.add(out.get(k,z),a.mul(v,w))
  return{k:v for k,v in out.items()if v[0]}
 basis=[decode(x['actual_monic_Q'])]+[{m:a.decode(c)for m,c in zip(mons,row)if c['real']}for row in f['actual_reduced_rows'][:3]];leads=[(0,0,2)]+[mons[j]for j in f['actual_pivot_columns']];assert all(p[m]==o for p,m in zip(basis,leads));P=decode(x['actual_unit_normalized_mainP']);R=dict(P);W=[{}for p in basis]
 while True:
  candidates=[(m,i)for m in R for i,l in enumerate(leads)if all(j>=k for j,k in zip(m,l))]
  if not candidates:break
  m,i=max(candidates,key=lambda t:(t[0][2],t[0][0],t[0][1],-t[1]));v=R[m];n=tuple(j-k for j,k in zip(m,leads[i]));W[i][n]=a.add(W[i].get(n,z),v);R=add(R,mul({n:a.neg(v)},basis[i]))
 replay=R
 for p,w in zip(basis,W):replay=add(replay,mul(p,w))
 assert replay==P
 print('ACTUAL_MAINP_REMAINDER',[(m,str(v[0].factor()),str(v[1].factor()))for m,v in R.items()],flush=True)
 out={'actual_P_remainder':encode(R),'actual_P_positive_four_monic_quadric_weights':list(map(encode,W)),'actual_four_monic_quotient_quadrics':list(map(encode,basis)),'actual_four_monic_leads':list(map(list,leads)),'all_ten_P_degree3_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/linear_parent_plane_small_P_membership.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_NATIVE_SMALL_P_REDUCTION',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
