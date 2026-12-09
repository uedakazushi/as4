"""Actual Q15 under K0 and its necessary linear n/C condition.
Map u^2=(k^2+k+1)/k and n=-C*(3k^2+3k+1)*u/(k^2+k+1).
The coefficient pairs have denominators in k only; both u roots are kept.
"""
import json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();z,o=a.Z,a.O;T=k*k+k+1;R=3*k*k+3*k+1;a.units.extend([k,T]);delta=a.norm(T,k);x=json.load(open(ROOT/'work/A_zero_C_unit_original_Q_four.json'));maxn=max(int(a.decode(c)[0].degrees()[0])for row in x['actual_original15Q']for c in row);rp=[o]
 for j in range(maxn):rp.append(a.mul(rp[-1],a.poly(R)))
 tc={};kc={};cc={}
 def power(poly,e,cache):
  if e not in cache:cache[e]=a.poly(poly**e)if e>=0 else a.norm(a.o,poly**(-e))
  return cache[e]
 def ev(poly):
  out=[z,z]
  for m,q in poly.to_dict().items():
   nn,uu,co,kk=map(int,m);half=(nn+uu)//2;parity=(nn+uu)%2;at=nn+co
   if at not in cc:cc[at]=a.poly(C**at)
   term=a.mul(a.poly(a.C.constant(q*((-1)**nn))),cc[at]);term=a.mul(term,rp[nn]);term=a.mul(term,power(T,half-nn,tc));term=a.mul(term,power(k,kk-half,kc));out[parity]=a.add(out[parity],term)
  return tuple(out)
 K=u*u*k-k*k-k-1;S=n*u*k+C*R;assert ev(K)==(z,z)and ev(S)==(z,z);assert ev(n)==(z,a.norm(-C*R,T))and ev(u)==(z,o)
 rows=[]
 for i,row in enumerate(x['actual_original15Q']):
  signal.alarm(120);out=[]
  for c in row:
   p,d=a.decode(c);assert d==a.o;v=ev(p)
   for w in v:
    assert all(int(e)<=0 for j,e in enumerate(w[1].degrees())if j!=3);a.unit(w[1])
   out.append(v)
  rows.append(out);print('K_ZERO_Q_FOUR_COEFFICIENT_MAP',i,'products',a.products,'degrees',a.maxdegrees,'seconds',time.monotonic()-st,flush=True)
 out={'status':'ACTUAL_Q15_FOUR_SOURCE_ON_K_ZERO_AND_N_C_NECESSARY_SCALAR_KEEPING_BOTH_U_ROOTS','actual_coefficient_basis':['1','u'],'actual_u_square':a.encode(delta),'actual_n_image_u_coefficient':a.encode(a.norm(-C*R,T)),'actual_K_image_zero_and_parent_scalar_image_zero':True,'actual_phase2_monomials':x['actual_phase2_monomials'],'actual_original15Q_coefficient_pairs':[[[a.encode(v)for v in pair]for pair in row]for row in rows],'all150_original_Q_coefficient_images_constructed_in_explicit_homomorphism':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_K_closed_Q_four_homomorphism.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_K_ZERO_ACTUAL_Q_HOMOMORPHISM',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
