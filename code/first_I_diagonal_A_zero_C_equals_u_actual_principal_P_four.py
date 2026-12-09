"""Actual principal Pfaffian on the ALLclosed C=u four-source.
Use the globally unit full12 phase inverse, no K or artificial G-Bezout pole.
Only working-unit uniform/diagonal congruences normalize the six-block.
"""
import functools,itertools,json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();a.units.append(k);z,o=a.Z,a.O;x=json.load(open(ROOT/'work/parent_A_zero_unit_source.json'));q=json.load(open(ROOT/'work/A_zero_C_equals_u_all_ratio_original_Q_four.json'));raw=[[a.decode(v)for v in row]for row in x['actual_original_phase_from_C_phase']];top=[[a.decode(v)for v in row]for row in q['actual_original_top_polynomial_four_source']];Cb=[[[a.decode(v)for v in row]for row in cb]for cb in x['actual_original_C_basis']];M=[list(row)for row in raw];V=[[o if i==j else z for j in range(12)]for i in range(12)];cache={}
 def unit(p):
  key=str(p)
  if key not in cache:
   try:a.unit(p);cache[key]=True
   except AssertionError:cache[key]=False
  return cache[key]
 for j in range(12):
  candidates=[(0 if unit(M[i][j][0])else 1,len(M[i][j][0].to_dict())+len(M[i][j][1].to_dict()),i)for i in range(j,12)if M[i][j][0]];assert candidates;_,_,i=min(candidates);M[i],M[j]=M[j],M[i];V[i],V[j]=V[j],V[i];iv=a.inv(M[j][j]);M[j]=[a.mul(v,iv)for v in M[j]];V[j]=[a.mul(v,iv)for v in V[j]]
  for i in range(12):
   if i==j or not M[i][j][0]:continue
   factor=M[i][j];M[i]=[a.sub(v,a.mul(factor,w))for v,w in zip(M[i],M[j])];V[i]=[a.sub(v,a.mul(factor,w))for v,w in zip(V[i],V[j])]
 for i,j in itertools.product(range(12),repeat=2):
  assert a.total(a.mul(raw[i][h],V[h][j])for h in range(12))==(o if i==j else z);assert a.total(a.mul(V[i][h],raw[h][j])for h in range(12))==(o if i==j else z)
 for row in V:
  for p,d in row:assert all(not m[0]and not m[2]and not m[3]for m in d.to_dict());a.unit(d)
 old=[[a.total(a.mul(V[i][h],top[h][j])for h in range(12))for j in range(4)]for i in range(12)]
 for i,j in itertools.product(range(12),range(4)):assert a.total(a.mul(raw[i][h],old[h][j])for h in range(12))==top[i][j]
 CC=[[[a.total(a.mul(Cb[h][i][j],old[h][p])for h in range(12))for p in range(4)]for j in range(6)]for i in range(6)]
 for i,j,p in itertools.product(range(6),range(6),range(4)):assert CC[i][j][p]==a.neg(CC[j][i][p])
 D=a.o
 for row in CC:
  for entry in row:
   for p,d in entry:D=a.pmul(D,d//D.gcd(d))
 a.unit(D);CC=[[[a.pmul(p,D//d)for p,d in entry]for entry in row]for row in CC];weights=[a.o for _ in range(6)]
 for i in range(6):
  for f in a.units:
   values=[v for j in range(6)if j!=i for v in CC[i][j]if v]
   if not values:continue
   count=0
   while all(not v%f for v in values):values=[v//f for v in values];count+=1
   if count:
    factor=f**count;weights[i]=a.pmul(weights[i],factor)
    for j in range(6):
     if i==j:continue
     CC[i][j]=[v//factor for v in CC[i][j]];CC[j][i]=[-v for v in CC[i][j]]
 print('CU_ACTUAL_CSS_SIX_SOURCE','products',a.products,'degrees',a.maxdegrees,'seconds',time.monotonic()-st,flush=True);m1=[tuple(int(h==j)for h in range(4))for j in range(4)];matrix=[[{m:p for m,p in zip(m1,entry)if p}for entry in row]for row in CC]
 def prod(A,B):
  out={}
  for m,v in A.items():
   for p,w in B.items():at=tuple(i+j for i,j in zip(m,p));out[at]=a.bound(out.get(at,a.z)+a.pmul(v,w))
  return{m:v for m,v in out.items()if v}
 @functools.lru_cache(None)
 def pf(ids):
  if not ids:return{(0,0,0,0):a.o}
  out={}
  for j in range(1,len(ids)):
   for m,v in prod(matrix[ids[0]][ids[j]],pf(ids[1:j]+ids[j+1:])).items():out[m]=a.bound(out.get(m,a.z)+(v if j%2 else-v))
  return{m:v for m,v in out.items()if v}
 P=pf(tuple(range(6)));G=a.z
 for p in P.values():G=G.gcd(p)
 U=a.o
 if G:
  for f in a.units:
   while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
 P={m:p//U for m,p in P.items()};rowproduct=a.o
 for v in weights:rowproduct=a.pmul(rowproduct,v)
 scale=a.norm(a.pmul(a.pmul(D,D),D),a.pmul(rowproduct,U));a.unit(scale[0]);a.unit(scale[1]);out={'status':'ACTUAL_PRINCIPAL_PF_ON_C_EQUALS_U_ALL_OTHER_NONZERO_RATIOS_FOUR_SOURCE','actual_global12_phase_inverse':[[a.encode(v)for v in row]for row in V],'actual_old12_phases_from_polynomial_four_source':[[a.encode(v)for v in row]for row in old],'actual_polynomial_six_CSS_source':[[[a.encode(a.poly(p))for p in entry]for entry in row]for row in CC],'actual_uniform_CSS_denominator_clearing_unit':a.encode(a.poly(D)),'actual_six_diagonal_row_unit_factors':[a.encode(a.poly(v))for v in weights],'actual_P_workingunit_content_removed':a.encode(a.poly(U)),'actual_normalized_P_equals_workingunit_times_original_P':a.encode(scale),'actual_normalized_principal_P':[[list(m),a.encode(a.poly(p))]for m,p in sorted(P.items())],'all288_global_phase_inverse_and48_top_back_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_actual_principal_P_four.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ACTUAL_CU_PRINCIPAL_P_FOUR',len(P),a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
