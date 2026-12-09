"""Actual Pf8 in the finite coefficient algebra u^2=r, z^2=D.

First eight indices only.  No rank inference from the fifteen necessary Q.
All denominators cleared and diagonal contents removed are working units.
"""
import functools,itertools,json,resource,signal,time
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','k'));n,r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;K=r*k-k*k-k-1;J=r-2*k-1;H=r-3*k-2;L=n*r+r*r-r+1;a.units=[n,n-1,n+1,n-3,r,r-1,r+1,k,k-1,k+1,K,J,H,L]
 co=json.load(open(ROOT/'work/A_zero_C_equals_u_actual_quadratic_algebra_coordinates.json'));cs=json.load(open(ROOT/'work/A_zero_C_equals_u_actual_twelve_C_r_source.json'));ph=[[a.decode(v)for v in pair]for pair in co['actual_phases_S_f_g_bhat']];D=a.decode(co['actual_quadratic_relation_rhs']);assert D[1]==a.o;D=D[0];Cp=cs['actual_polynomial_four_phase_C_r_u'];size=8
 X=[]
 for i in range(size):
  row=[]
  for j in range(size):
   entry=[a.Z for _ in range(4)]
   for q,b,e in itertools.product(range(4),range(2),range(2)):
    entry[b+2*e]=a.add(entry[b+2*e],a.mul(a.poly(fmpq_mpoly(Cp[i][j][q][e],a.C)),ph[q][b]))
   row.append(entry)
  X.append(row)
 for i,j in itertools.product(range(size),repeat=2):assert X[i][j]==[a.neg(v)for v in X[j][i]]
 den=a.o
 for row in X:
  for entry in row:
   for p,d in entry:den=a.pmul(den,d//den.gcd(d))
 a.unit(den);X=[[[a.pmul(p,den//d)for p,d in entry]for entry in row]for row in X];rowunits=[a.o for _ in range(size)]
 for i in range(size):
  common=a.z
  for j in range(size):
   if j==i:continue
   for v in X[i][j]:common=common.gcd(v)
  if not common:continue
  for f in a.units:
   count=0
   while not common.is_constant()and not common%f:common=common//f;count+=1
   if count:
    factor=f**count;rowunits[i]=a.pmul(rowunits[i],factor)
    for j in range(size):
     if j==i:continue
     X[i][j]=[v//factor for v in X[i][j]];X[j][i]=[-v for v in X[i][j]]
 print('CU_ACTUAL_C8_FINITE_SOURCE',a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,'entrymax',max(len(v.to_dict())for row in X for en in row for v in en),flush=True)
 def mul(A,B):
  out=[a.z for _ in range(4)]
  for i,v in enumerate(A):
   if not v:continue
   for j,w in enumerate(B):
    if not w:continue
    at=i^j;term=a.pmul(v,w)
    if(i&1)and(j&1):term=a.pmul(term,D)
    if(i&2)and(j&2):term=a.pmul(term,r)
    out[at]=a.bound(out[at]+term)
  return out
 @functools.lru_cache(None)
 def pf(ids):
  if not ids:return[a.o,a.z,a.z,a.z]
  ans=[a.z for _ in range(4)]
  for j in range(1,len(ids)):
   term=mul(X[ids[0]][ids[j]],pf(ids[1:j]+ids[j+1:]));ans=[a.bound(v+(w if j%2 else-w))for v,w in zip(ans,term)]
  return ans
 P6=pf(tuple(range(6)));print('CU_ACTUAL_P6_FINITE',a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True);P8=pf(tuple(range(8)))
 def primitive(V):
  common=a.z
  for v in V:common=common.gcd(v)
  unit=a.o
  if common:
   for f in a.units:
    while not common.is_constant()and not common%f:common=common//f;unit=a.pmul(unit,f)
  return [[str(v//unit)for v in V],str(unit)]
 out={'status':'ACTUAL_FIRST_EIGHT_PFAFFIAN_IN_RANK_FOUR_FINITE_COEFFICIENT_ALGEBRA','coefficient_order':['1','z','u','u*z'],'quadratic_relations':['u^2=r','z^2='+str(D)],'actual_additional_uniform_denominator_unit':str(den),'actual_additional_diagonal_removed_row_units':list(map(str,rowunits)),'actual_polynomial_first_eight_C_finite_algebra':[[list(map(str,en))for en in row]for row in X],'actual_P6':primitive(P6),'actual_P8':primitive(P8),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_actual_Pf8_quadratic_algebra.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_ACTUAL_PF8_FINITE_ALGEBRA',a.products,a.maxdegrees,a.maxbits,out['seconds'],'nonzero',[(i,len(v.to_dict()))for i,v in enumerate(P8)if v],flush=True);return out
if __name__=='__main__':run()
