"""The actual twelve by twelve alternating C, four phases and u^2=r descent.

Only working-unit scalar and diagonal congruences are used.  The physical
phase convention is (S,F,G,b)=(S,u*f,g,u*bhat), r=u^2.
"""
import itertools,json,resource,signal,time
from flint import fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,CC,k=a.C.gens();a.units.append(k)
 source=json.load(open(ROOT/'work/parent_A_zero_unit_source.json'));p=json.load(open(ROOT/'work/A_zero_C_equals_u_actual_principal_P_four.json'));Cb=[[[a.decode(v)for v in row]for row in cb]for cb in source['actual_original_C_basis']];N=[[a.decode(v)for v in row]for row in p['actual_old12_phases_from_polynomial_four_source']]
 X=[[[a.mul(a.total(a.mul(Cb[h][i][j],N[h][q])for h in range(12)),a.poly(u if q in(1,3)else a.o))for q in range(4)]for j in range(12)]for i in range(12)]
 for i,j,q in itertools.product(range(12),range(12),range(4)):assert X[i][j][q]==a.neg(X[j][i][q])
 D=a.o
 for row in X:
  for entry in row:
   for v,d in entry:D=a.pmul(D,d//D.gcd(d))
 a.unit(D);X=[[[a.pmul(v,D//d)for v,d in entry]for entry in row]for row in X];weights=[a.o for _ in range(12)]
 for i in range(12):
  for f in a.units:
   values=[v for j in range(12)if i!=j for v in X[i][j]if v];count=0
   if not values:continue
   while all(not v%f for v in values):values=[v//f for v in values];count+=1
   if count:
    factor=f**count;weights[i]=a.pmul(weights[i],factor)
    for j in range(12):
     if j==i:continue
     X[i][j]=[v//factor for v in X[i][j]];X[j][i]=[-v for v in X[i][j]]
 ctx=fmpq_mpoly_ctx.get(('n','r','k'))
 def descend(v):
  out=[{},{}]
  for m,c in v.to_dict().items():
   assert m[2]==0;at=(m[0],m[1]//2,m[3]);out[m[1]%2][at]=c
  return [ctx.from_dict(v)for v in out]
 Y=[[[descend(v)for v in X[i][j]]for j in range(12)]for i in range(12)]
 out={'status':'ACTUAL_TWELVE_C_FOUR_SOURCE_WITH_WORKING_UNIT_CONGRUENCES_AND_U2_EQUALS_R','actual_original_C_uniform_denominator':a.encode(a.poly(D)),'actual_diagonal_removed_row_units':[a.encode(a.poly(v))for v in weights],'parameters':['n','r','k'],'phase_order':['S','f','g','bhat'],'coefficient_order':['1','u'],'actual_polynomial_four_phase_C_r_u':[[[[str(v)for v in pair]for pair in entry]for entry in row]for row in Y],'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}
 signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_actual_twelve_C_r_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_ACTUAL_TWELVE_C_R_SOURCE',a.products,a.maxdegrees,a.maxbits,out['seconds'],'maxprofile',max(len(v.to_dict())for row in Y for entry in row for pair in entry for v in pair),flush=True);return out
if __name__=='__main__':run()
