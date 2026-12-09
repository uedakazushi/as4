"""Exact common scalar factor, excluding only actual recognition base units.

r2*s+1 is NOT stripped: ThreeL158 does not prove constructedrecognition!
Native exactdivisions plus degree-preserving modularcoprimequotients.
"""
import argparse,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly,nmod_poly
from first_I_diagonal_quadratic_parent_closed_field_unit_gcd import Field
import math

def rr(a,M):
 if not a:return fmpq(0)
 bound=math.isqrt(M//2);r0,r1=M,a;t0,t1=0,1
 while abs(r1)>bound:
  q,r=divmod(r0,r1);r0,r1=r1,r;t0,t1=t1,t0-q*t1
 if t1<0:r1,t1=-r1,-t1
 if not t1 or t1>bound or math.gcd(r1,t1)!=1:return None
 return fmpq(r1,t1)
from first_I_reflected_regular_points import ROOT,archive

def run(paths):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));F=Field(6);Z=fmpq_poly([]);one=fmpq_poly([1]);units=[(fmpq_poly([0,1]),Z),(fmpq_poly([-1]),fmpq_poly([0,0,1])),(fmpq_poly([3]),fmpq_poly([0,0,1]))];residual=[];removed=[]
 for path in paths:
  r=archive(path);Q=tuple(fmpq_poly(list(map(fmpq,co)))for co in r['Q_in_r_field_coefficients']);rec=[]
  for idx,U in enumerate(units):
   while max(q.degree()for q in Q)>0:
    G=F.gcd(Q,U)
    if max(q.degree()for q in G)==0:break
    q,rem=F.divmod(Q,G);assert not any(rem);uu,ur=F.divmod(U,G);assert not any(ur)and F.mul(q,G)==Q and F.mul(uu,G)==U;Q=q;rec.append({'baseunit_index':idx,'removed_exact_divisor':[list(map(str,c.coeffs()))for c in G]})
  residual.append(Q);removed.append(rec)
 prime=2**59;M=1;CRT=None;degree=None;candidate=None;witness=None
 for count in range(1,9):
  while True:
   prime=int(sp.nextprime(prime+1))
   if pow(32,(prime-1)//2,prime)==1:break
  root=int(sp.sqrt_mod(32,prime));sv=[(-6+root)*pow(2,-1,prime)%prime,(-6-root)*pow(2,-1,prime)%prime]
  def mod(q):return nmod_poly([int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime for c in q.coeffs()],prime)
  polys=[[mod(a)+s*mod(b)for a,b in residual]for s in sv];gs=[v[0].gcd(v[1])for v in polys];assert gs[0].degree()==gs[1].degree();deg=int(gs[0].degree())
  if degree is None:degree=deg
  assert degree==deg;iv=pow((sv[1]-sv[0])%prime,-1,prime);vals=[]
  for k in range(deg+1):B=(int(gs[1][k])-int(gs[0][k]))*iv%prime;A=(int(gs[0][k])-sv[0]*B)%prime;vals.extend([A,B])
  if CRT is None:CRT=vals;M=prime
  else:
   inv=pow(M%prime,-1,prime);CRT=[x+M*((y-x)%prime*inv%prime)for x,y in zip(CRT,vals)];M*=prime
  cs=[rr(x,M)for x in CRT];print('Q0_REAL_Q_RECOGNITION_COMMON_FACTOR',count,'degree',deg,'modulusbits',M.bit_length(),flush=True)
  if any(c is None for c in cs):continue
  candidate=tuple(fmpq_poly([cs[2*k+c]for k in range(deg+1)])for c in range(2));quotients=[]
  for Q in residual:
   q,rem=F.divmod(Q,candidate)
   if any(rem):break
   assert F.mul(q,candidate)==Q;quotients.append(q)
  if len(quotients)!=2:continue
  qmods=[mod(a)+sv[0]*mod(b)for a,b in quotients]
  if any(q.degree()!=max(a.degree(),b.degree())for q,(a,b)in zip(qmods,quotients)):continue
  g,a,b=qmods[0].xgcd(qmods[1]);assert a*qmods[0]+b*qmods[1]==g
  if g!=1:continue
  witness={'prime':prime,'s_root':sv[0],'degree_preserved':True,'quotients_mod_p':[list(map(int,q.coeffs()))for q in qmods],'actual_Bezout_coefficients_mod_p':[list(map(int,q.coeffs()))for q in[a,b]],'exact_all_coefficient_identity_one':True};break
 assert witness is not None,'bounded8primecommonfactorreconstructionnotproved';out={'status':'EXACT_CLOSED_Q0_REAL_Q_RECOGNITION_COMMON_POLAR_FACTOR_ONLY','actual_baseunit_order':['r','r2*s-1','r2*s+3'],'actual_removed_baseunit_divisors':removed,'actual_remaining_common_factor':[list(map(str,q.coeffs()))for q in candidate],'actual_remaining_degree':degree,'exact_division_of_both_original_Q':True,'degree_preserving_nonzero_charzero_resultant_witness':witness,'scope':'Onlydisplayedcommonfactorrootsremainforrecognition;NOstrippingn1orpriorThreeLclosedpointsasifrecognitionwereproved.','native_field_products':F.products,'maximum_native_degree':F.max_degree,'maximum_native_coefficient_bits':F.max_bits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/after_threeL_q0_real_Q_recognition_common_poles.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_Q0_REAL_Q_RECOGNITION_EXACT_COMMON_POLES','degree',degree,'factor',[str(q)for q in candidate],'seconds',time.monotonic()-st,flush=True);return out
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('paths',nargs=2);a=ap.parse_args();run(a.paths)
