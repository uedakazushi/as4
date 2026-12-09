"""Exact unit-factor divisions and a degree-preserving modular resultant test.

A polynomial gcd=1 after good reduction implies a nonzero characteristic-zero
resultant. This certifies no common root over the entire algebraic closure;
it is not testing finitely many values of the parameter r.
"""
import argparse,hashlib,json,math,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly,nmod_poly
from first_I_reflected_regular_points import ROOT,archive
Z=fmpq_poly([]);ONE=fmpq_poly([1])
class Field:
 def __init__(self,c1,rs_one=False,r_one=False):self.r_one=r_one;self.rs_one=rs_one;self.c1=c1;self.products=0;self.max_bits=0;self.max_degree=0
 def bound(self,A):
  for q in A:
   self.max_degree=max(self.max_degree,int(q.degree()));self.max_bits=max(self.max_bits,int(q.numer().height_bits()),int(q.denom()).bit_length());assert self.max_degree<=1600 and self.max_bits<=40000
  return A
 def mul(self,A,B):
  self.products+=3;assert self.products<=1000000;a,b=A;c,d=B;p0=a*c;p1=b*d;p2=(a+b)*(c+d);return self.bound((p0-p1,p2-p0-(self.c1+1)*p1))
 def invscalar(self,a,b):
  norm=a*a-self.c1*a*b+b*b;assert norm;return((a-self.c1*b)/norm,-b/norm)
 def divmod(self,F,G):
  self.bound(F);self.bound(G);a,b=F;c,d=G;deg=max(c.degree(),d.degree());assert deg>=0;iv=self.invscalar(c[deg],d[deg]);qa,qb=Z,Z
  for _ in range(1602):
   cur=max(a.degree(),b.degree())
   if cur<deg:return self.bound((qa,qb)),self.bound((a,b))
   shift=cur-deg;lc=self.mul((fmpq_poly([a[cur]]),fmpq_poly([b[cur]])),(fmpq_poly([iv[0]]),fmpq_poly([iv[1]])));term=(lc[0].left_shift(shift),lc[1].left_shift(shift));qa+=term[0];qb+=term[1];prod=self.mul(term,G);a-=prod[0];b-=prod[1];self.bound((a,b))
  raise AssertionError('divisioniterationbound')
 def monic(self,A):
  degree=max(q.degree()for q in A);assert degree>=0;iv=self.invscalar(A[0][degree],A[1][degree]);return self.mul(A,(fmpq_poly([iv[0]]),fmpq_poly([iv[1]])))
 def gcd(self,A,B):
  for _ in range(1602):
   if not any(B):return self.monic(A)
   _,rem=self.divmod(A,B);A,B=B,self.monic(rem)if any(rem)else rem
  raise AssertionError('gcditerationbound')
 def strip(self,Q):
  units=[(fmpq_poly([0,1]),Z),(fmpq_poly([-1]),fmpq_poly([0,0,1])),(ONE,fmpq_poly([0,0,1])),(fmpq_poly([3]),fmpq_poly([0,0,1]))];out=[];current=Q;divisors=[]
  if self.rs_one:units.append((fmpq_poly([self.c1,1]),ONE))
  if self.r_one:units.append((fmpq_poly([-1,1]),Z))
  for index,U in enumerate(units):
   count=0
   while max(q.degree()for q in current)>0:
    G=self.gcd(current,U)
    if max(q.degree()for q in G)==0:break
    quotient,rem=self.divmod(current,G);assert not any(rem);unitquot,unitrem=self.divmod(U,G);assert not any(unitrem);assert self.mul(quotient,G)==current and self.mul(unitquot,G)==U
    divisors.append({'unit_index':index,'removed_divisor':[list(map(str,q.coeffs()))for q in G],'exact_unit_quotient':[list(map(str,q.coeffs()))for q in unitquot]});current=quotient;count+=1
   out.append(count)
  return current,{'multiplicity_counts':out,'actual_divisors_of_units':divisors}

def run(paths,rs_one=False,r_one=False):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));records=[archive(p)for p in paths];c1=records[0]['minimal_polynomial'][1];assert all(r['minimal_polynomial']==[1,c1,1]for r in records);F=Field(c1,rs_one,r_one);residual=[];exponents=[]
 for r in records:
  Q=tuple(fmpq_poly(list(map(fmpq,co)))for co in r['Q_in_r_field_coefficients']);assert any(Q);rem,exp=F.strip(Q);residual.append(rem);exponents.append(exp)
 print('EXACT_FIELD_UNIT_DIVISIONS','qdegrees',[max(q.degree()for q in rem)for rem in residual],'removed_factor_counts',[x['multiplicity_counts']for x in exponents],flush=True)
 prime=1000;witness=None;attempts=[]
 for _ in range(16):
  signal.alarm(120);prime=int(sp.nextprime(prime+1));disc=c1*c1-4
  if pow(disc%prime,(prime-1)//2,prime)!=1:continue
  root=(-c1+int(sp.sqrt_mod(disc,prime)))*pow(2,-1,prime)%prime
  def mod(q):return nmod_poly([int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime for c in q.coeffs()],prime)
  try:polys=[mod(a)+root*mod(b)for a,b in residual]
  except ValueError:continue
  if any(p.degree()!=max(a.degree(),b.degree())for p,(a,b)in zip(polys,residual)):continue
  assert len(polys)==2;g,s,t=polys[0].xgcd(polys[1]);assert s*polys[0]+t*polys[1]==g;attempts.append({'p':prime,'root':root,'gcd_degree':int(g.degree())});print('FULL_PARAMETER_MODULAR_GCD',prime,root,g.degree(),flush=True)
  if g.degree()==0:
   assert g==1;witness={'p':prime,'s_root':root,'minimal_polynomial_zero':(root*root+c1*root+1)%prime==0,'degree_preserved':True,'residual_polynomials_mod_p':[[int(v)for v in q.coeffs()]for q in polys],'positive_Bezout_s_t_mod_p':[[int(v)for v in q.coeffs()]for q in[s,t]],'all_modular_coefficients_positive_identity_one':True};break
 assert witness is not None,('no_coprimality_witness',attempts)
 out={'status':'EXACT_CLOSED_FIELD_UNIT_REMOVAL_AND_NONZERO_CHARZERO_RESULTANT','minimal_polynomial':[1,c1,1],'inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in paths},'base_units_in_order':['r','r2*s-1','r2*s+1(n1glued158)','r2*s+3'],'exact_unit_factor_exponents':exponents,'additional_closed_factors_separately_glued':(['r+c1+s;rs=1']if rs_one else[])+(['r-1;r=1']if r_one else[]),'actual_residuals':[[list(map(str,q.coeffs()))for q in rem]for rem in residual],'nonzero_resultant_witness':witness,'logical_bridge':'Good reduction with preserved r degrees and modular Bezout1 makes the field-valued resultant nonzero in characteristic0. Hence residual polynomials have no common root over any algebraic closure;both full Q may vanish together only on the displayed base units and any explicitly separated closed factor.','native_field_polynomial_products':F.products,'maximum_native_degree':F.max_degree,'maximum_native_coefficient_bits':F.max_bits,'seconds':time.monotonic()-st};assert time.monotonic()-st<600;signal.alarm(0);print('PASS_ALL_CLOSED_FIELD_COPRIMALITY',time.monotonic()-st,flush=True);return out
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('paths',nargs=2);ap.add_argument('--rs-one',action='store_true');ap.add_argument('--r-one',action='store_true');a=ap.parse_args();out=run(a.paths,a.rs_one,a.r_one);print(json.dumps({k:v for k,v in out.items()if k not in['actual_residuals','nonzero_resultant_witness']},indent=2))
