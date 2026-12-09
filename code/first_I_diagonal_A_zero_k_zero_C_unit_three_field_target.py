"""Small exact target solve at the genuine closed stratum C=k=0.
Intermediate pivots can be nonunits; only FINAL denominators determine scope.
"""
import json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic
from first_I_diagonal_parent_A_zero_beta_square_positive_replay import source

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();a.units.extend([a.parentC,a.u-a.parentC]);z,o=a.Z,a.O;x=json.load(open(ROOT/'work/A_zero_k_zero_C_unit_three_quadric_unit_frame.json'));x={'actual_remaining_rows':[[[j,v]for j,v in enumerate(row)if v['real']]for row in x['actual_quadric_rows'][x['rank']:]],'actual_remaining_positive_source_weights':[[[j,v]for j,v in enumerate(row)if v['real']]for row in x['actual_positive_original15Q_weights'][x['rank']:]],'actual_target_remainder':[[5,a.encode(o)]],'actual_positive_beta_square_weights':[]};R=[{j:a.decode(v)for j,v in row}for row in x['actual_remaining_rows']];W=[{j:a.decode(v)for j,v in row}for row in x['actual_remaining_positive_source_weights']];T={j:a.decode(v)for j,v in x['actual_target_remainder']};positive={j:a.decode(v)for j,v in x['actual_positive_beta_square_weights']};rank=0;piv=[]
 def sub(A,B,c):
  A=dict(A)
  for j,v in B.items():A[j]=a.sub(A.get(j,z),a.mul(c,v))
  return{j:v for j,v in A.items()if v[0]}
 while T and rank<len(R):
  candidates=[((len(n.to_dict())+len(d.to_dict()),len(R[i]),0 if j in T else 1,j,i),i,j)for i in range(rank,len(R))for j,(n,d)in R[i].items()if n]
  if not candidates:break
  _,i,j=min(candidates);R[rank],R[i]=R[i],R[rank];W[rank],W[i]=W[i],W[rank];iv=a.inv(R[rank][j]);R[rank]={q:a.mul(v,iv)for q,v in R[rank].items()};W[rank]={q:a.mul(v,iv)for q,v in W[rank].items()};factor=T.get(j,z)
  if factor[0]:
   T=sub(T,R[rank],factor)
   for q,v in W[rank].items():positive[q]=a.add(positive.get(q,z),a.mul(factor,v))
  for i in range(rank+1,len(R)):
   if j in R[i]:factor=R[i][j];R[i]=sub(R[i],R[rank],factor);W[i]=sub(W[i],W[rank],factor)
  piv.append(j);rank+=1;print('C0_K0_TARGET_FIELD_PIVOT',rank,'phase',j,'remaining',len(T),'products',a.products,'degree',a.maxdegrees,'seconds',time.monotonic()-st,flush=True)
 out={'status':'UNPROVED_TARGET_REMAINS'if T else'EXACT_POSITIVE_TARGET_IDENTITY_REQUIRING_FINAL_DENOMINATOR_AUDIT','actual_positive_weights':[[j,a.encode(v)]for j,v in sorted(positive.items())],'actual_target_remainder':[[j,a.encode(v)]for j,v in sorted(T.items())],'rank':rank,'native_products':a.products,'native_max_degrees':a.maxdegrees,'seconds':time.monotonic()-st};nonunit=[]
 if not T:
  q=json.load(open(ROOT/'work/A_zero_k_zero_C_unit_AS_three_source.json'));original=[[a.decode(v)for v in row]for row in q['actual_original15Q_three_source']];target=5
  for j in range(6):assert a.total(a.mul(w,original[i][j])for i,w in positive.items())==(o if j==target else z),('ALL6_THREE_PHASE_TARGET_COEFFICIENTS',j)
  for i,w in positive.items():
   try:a.unit(w[1])
   except AssertionError:nonunit.append([i,str(w[1].factor())])
  out['actual_nonworkingunit_denominators']=nonunit;out['all28_native_original_coefficients_exact']=True
  if not nonunit:out['status']='ALL_CLOSED_C0_K0_BETA_SQUARE_POSITIVE_IDENTITY_UNIT_DENOMINATORS'
 signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_k_zero_C_unit_three_field_target.json').write_text(json.dumps(out,indent=2)+'\n');print('C0_K0_FIELD_TARGET_RESULT',out['status'],'nonunit',len(nonunit),'seconds',time.monotonic()-st,flush=True);return out
if __name__=='__main__':run()
