"""Literal general-ratio parent matrix on the closed divisor A=0.
n0/n1 already classified; kappa=i*k, k=+-1 separately completed.
Only structural units and k+-1 are inverted, NOT k or k^2+1.
"""
import json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

class AZeroArithmetic(Arithmetic):
 def __init__(self):
  super().__init__();self.C=fmpq_mpoly_ctx.get(('n','u','C','k'));self.h,self.u,self.parentC,self.ratio=self.C.gens();n,u,c,k=self.C.gens();self.z=self.C.constant(0);self.o=self.C.constant(1);self.Z=(self.z,self.o);self.O=(self.o,self.o);self.maxdegrees=[0]*4;self.units=[n,n-1,n+1,n-3,u,u-1,u+1,u*u+1,k-1,k+1]

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();z,o=a.Z,a.O;src=archive('certificates/first_I_diagonal_general_parent_indexed_rank_open_unique_rank4_ghost_and_Punit_AS_exclusion.json.gz')['fresh_actual_regular_tensor_source']
 def poly5(row):
  out={}
  for m,q in row:
   assert len(m)==5
   if m[2]:continue
   key=(m[0],m[1],m[3],m[4]);out[key]=out.get(key,fmpq(0))+fmpq(q)
  return a.C.from_dict(out)
 def dec5(c):assert not c['imag'];return a.norm(poly5(c['real']),poly5(c['den']))
 M=[[dec5(c)for c in row]for row in src['actual_parent_matrix']];Cb=[[[dec5(c)for c in row]for row in cb]for cb in src['actual_C_basis']];raw=[[dec5(c)for c in row]for row in src['original_phase_from_actual_C_phase']];HN=[[dec5(c)for c in row]for row in src['actual_descended_dual_rows_HN']];R=[list(row)for row in M];W=[[o if i==j else z for j in range(12)]for i in range(12)];rank=0;piv=[];cache={}
 def isunit(p):
  key=str(p)
  if key not in cache:
   try:a.unit(p);cache[key]=True
   except AssertionError:cache[key]=False
  return cache[key]
 while rank<12:
  candidates=[]
  for i in range(rank,12):
   for j in range(12):
    if j in piv or not R[i][j][0]:continue
    n,d=R[i][j]
    if isunit(n):candidates.append(((len(n.to_dict())+len(d.to_dict()),max(map(int,n.degrees())),j,i),i,j))
  if not candidates:break
  _,i,j=min(candidates);R[rank],R[i]=R[i],R[rank];W[rank],W[i]=W[i],W[rank];iv=a.inv(R[rank][j]);R[rank]=[a.mul(v,iv)for v in R[rank]];W[rank]=[a.mul(v,iv)for v in W[rank]]
  for i in range(12):
   if i==rank or not R[i][j][0]:continue
   value=R[i][j];R[i]=[a.sub(v,a.mul(value,w))for v,w in zip(R[i],R[rank])];W[i]=[a.sub(v,a.mul(value,w))for v,w in zip(W[i],W[rank])]
  piv.append(j);rank+=1;print('PARENT_A0_UNIT_PIVOT',rank,'column',j,'products',a.products,'degrees',a.maxdegrees,'seconds',time.monotonic()-st,flush=True)
 remaining=[i for i in range(rank,12)if any(v[0]for v in R[i])];free=[j for j in range(12)if j not in piv];N=[[o if i==j else z for j in free]for i in range(12)];complete=not remaining
 if complete:
  for i,p in enumerate(piv):N[p]=[a.neg(R[i][j])for j in free]
  for i in range(12):
   for k in range(len(free)):assert a.total(a.mul(M[i][j],N[j][k])for j in range(12))==z
  for i,p in enumerate(piv):
   for j in range(12):assert a.total(a.mul(W[i][k],M[k][j])for k in range(12))==R[i][j]
  for i in range(12):
   for j in range(12):
    value=a.sub(o if i==j else z,N[i][free.index(j)]if j in free else z);assert value==(R[piv.index(i)][j]if i in piv else z)
 out={'status':'ALL_CLOSED_A0_ORIGINAL_PARENT_UNIT_KERNEL_COMPLETE'if complete else'PARTIAL_A0_PARENT_UNIT_PIVOTS_NOT_FULL_COVER','parameters':['n','u','C','k'],'declared_workingunits':list(map(str,a.units)),'actual_original_parent_matrix_A_zero':[[a.encode(v)for v in row]for row in M],'actual_original_C_basis':[[[a.encode(v)for v in row]for row in cb]for cb in Cb],'actual_original_phase_from_C_phase':[[a.encode(v)for v in row]for row in raw],'actual_descended_dual_rows_HN_A_zero':[[a.encode(v)for v in row]for row in HN],'rank':rank,'actual_pivot_columns':piv,'actual_free_phase_columns':free,'actual_reduced_parent_matrix':[[a.encode(v)for v in row]for row in R],'actual_positive_original_parent_row_weights':[[a.encode(v)for v in row]for row in W],'actual_kernel_basis':[[a.encode(v)for v in row]for row in N]if complete else None,'remaining_nonzero_rows':remaining,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st,'scope':'Sourceonly,currentunclassifiedratioskappa=i*k,k2!=1,closedA0,D1;C mayzero,k mayzero or+-i. n0/n1completedseparately. NoASexclusionclaimed.'};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/parent_A_zero_unit_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PARENT_A0_UNIT_SOURCE_RESULT','rank',rank,'remaining',remaining,'products',a.products,'degrees',a.maxdegrees,'seconds',out['seconds'],flush=True);return out
if __name__=='__main__':run()
