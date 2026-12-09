"""Minimal positive beta^2 target from original15Q and three parent rows.
Native unit elimination only; incomplete elimination is NOT a proof.
"""
import json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();z,o=a.Z,a.O;x=json.load(open(ROOT/'work/parent_A_zero_seven_beta_Q_source.json'));mons=list(map(tuple,x['actual_phase2_monomials']));mi={m:j for j,m in enumerate(mons)};original=[];labels=[]
 for i,row in enumerate(x['actual_necessary_linear_parent_rows']):
  line=list(map(a.decode,row))
  for j in range(7):
   quad={}
   for k,v in enumerate(line):
    if not v[0]:continue
    m=tuple(int(p==j)+int(p==k)for p in range(7));quad[mi[m]]=a.add(quad.get(mi[m],z),v)
   original.append(quad);labels.append(['parent_row',i,j])
 for i,row in enumerate(x['actual_original15Q']):original.append({j:a.decode(v)for j,v in enumerate(row)if v['real']});labels.append(['originalQ',i])
 N=len(original);assert N==36 and N*len(mons)<=2000000;R=[dict(row)for row in original];W=[{i:o}for i in range(N)];targetcol=mi[(0,0,2,0,0,0,0)];T={targetcol:o};positive={};rank=0;piv=[];cache={}
 def isunit(p):
  key=str(p)
  if key not in cache:
   try:a.unit(p);cache[key]=True
   except AssertionError:cache[key]=False
  return cache[key]
 def rowsub(A,B,c):
  out=dict(A)
  for j,v in B.items():out[j]=a.sub(out.get(j,z),a.mul(c,v))
  return{j:v for j,v in out.items()if v[0]}
 while rank<min(N,len(mons))and T:
  candidates=[]
  for i in range(rank,N):
   for j,v in R[i].items():
    if j in piv or not v[0]:continue
    n,d=v
    if isunit(n):candidates.append(((0 if j in T else 1,len(n.to_dict())+len(d.to_dict()),max(map(int,n.degrees())),j,i),i,j))
  if not candidates:break
  _,i,j=min(candidates);R[rank],R[i]=R[i],R[rank];W[rank],W[i]=W[i],W[rank];iv=a.inv(R[rank][j]);R[rank]={c:a.mul(v,iv)for c,v in R[rank].items()};W[rank]={c:a.mul(v,iv)for c,v in W[rank].items()};factor=T.get(j,z)
  if factor[0]:
   T=rowsub(T,R[rank],factor)
   for c,v in W[rank].items():positive[c]=a.add(positive.get(c,z),a.mul(factor,v))
  for i in range(rank+1,N):
   value=R[i].get(j,z)
   if not value[0]:continue
   R[i]=rowsub(R[i],R[rank],value);W[i]=rowsub(W[i],W[rank],value)
  piv.append(j);rank+=1;print('A0_BETA_SQUARE_UNIT_PIVOT',rank,'phase',mons[j],'target_remaining',len(T),'products',a.products,'degrees',a.maxdegrees,'seconds',time.monotonic()-st,flush=True);assert time.monotonic()-st<600
 success=not T
 if success:
  for j in range(len(mons)):assert a.total(a.mul(w,original[i].get(j,z))for i,w in positive.items())==(o if j==targetcol else z),('ALL28_ORIGINAL_BETA_SQUARE_COEFFICIENTS',j)
  for v in positive.values():a.unit(v[1])
 def encrow(row):return[[int(j),a.encode(v)]for j,v in sorted(row.items())]
 out={'status':'ALL_CLOSED_A0_BETA_SQUARE_POSITIVE_ORIGINAL_Q_AND_PARENT_IDENTITY'if success else'PARTIAL_A0_BETA_SQUARE_UNIT_MODULE_NOT_A_PROOF','actual_source_labels':labels,'actual_phase2_monomials':list(map(list,mons)),'actual_target_column':targetcol,'unit_pivot_rank':rank,'actual_pivot_columns':piv,'actual_positive_beta_square_weights':encrow(positive),'actual_target_remainder':encrow(T),'actual_remaining_rows':[encrow(row)for row in R[rank:]],'actual_remaining_positive_source_weights':[encrow(row)for row in W[rank:]],'all28_original_identity_coefficients_exact':success,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/parent_A_zero_beta_square_unit_module.json').write_text(json.dumps(out,indent=2)+'\n');print('A0_BETA_SQUARE_MODULE_RESULT',out['status'],'rank',rank,'target_terms',len(T),'products',a.products,'degrees',a.maxdegrees,'seconds',out['seconds'],flush=True);return out
if __name__=='__main__':run()
