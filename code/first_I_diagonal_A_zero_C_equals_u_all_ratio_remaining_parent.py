"""Two explicit unit pivots in the genuine closed branch C=u,ALL remaining k."""
import json,resource,signal,time,itertools
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();a.units.append(k);z,o=a.Z,a.O;x=json.load(open(ROOT/'work/parent_A_zero_seven_beta_Q_source.json'))
 def spec(v):
  def pp(p):
   d={}
   for m,c in p.to_dict().items():
    at=(m[0],m[1]+m[2],0,m[3]);d[at]=d.get(at,0)+c
   return a.C.from_dict(d)
  return a.norm(pp(v[0]),pp(v[1]))
 L=[[spec(a.decode(c))for c in row]for row in x['actual_necessary_linear_parent_rows']];E=[a.sub(v,a.mul(a.poly(u*(k+2)),w))for v,w in zip(L[1],L[0])];S=[a.add(v,w)for v,w in zip(L[0],L[2])];R=[E,S]+[list(row)for row in L];W=[[a.poly(-u*(k+2)),o,z],[o,z,o]]+[[o if i==j else z for j in range(3)]for i in range(3)];rank=0;piv=[]
 while rank<3:
  cand=[]
  for i in range(rank,len(R)):
   for j,v in enumerate(R[i]):
    if j in piv or not v[0]:continue
    try:a.unit(v[0]);a.unit(v[1]);cand.append((len(v[0].to_dict())+len(v[1].to_dict()),j,i))
    except AssertionError:pass
  if not cand:break
  _,j,i=min(cand);R[i],R[rank]=R[rank],R[i];W[i],W[rank]=W[rank],W[i];iv=a.inv(R[rank][j]);R[rank]=[a.mul(v,iv)for v in R[rank]];W[rank]=[a.mul(v,iv)for v in W[rank]]
  for i in range(len(R)):
   if i==rank or not R[i][j][0]:continue
   v=R[i][j];R[i]=[a.sub(c,a.mul(v,d))for c,d in zip(R[i],R[rank])];W[i]=[a.sub(c,a.mul(v,d))for c,d in zip(W[i],W[rank])]
  piv.append(j);rank+=1
 for i in range(len(R)):
  for j in range(7):assert a.total(a.mul(W[i][h],L[h][j])for h in range(3))==R[i][j]
 out={'rank':rank,'actual_pivot_columns':piv,'actual_original_three_rows':[[a.encode(c)for c in row]for row in L],'actual_reduced_parent_rows':[[a.encode(c)for c in row]for row in R],'actual_positive_original_parent_weights':[[a.encode(c)for c in row]for row in W],'native_products':a.products,'native_max_degrees':a.maxdegrees,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/A_zero_C_equals_u_all_ratio_remaining_parent.json').write_text(json.dumps(out,indent=2)+'\n');print('C_EQUALS_U_ALL_RATIO_PARENT',rank,piv,a.products,a.maxdegrees,out['seconds'],flush=True)
 for i,row in enumerate(R[rank:],rank):
  if any(v[0]for v in row):print('REMAINING',i,[(j,str(v[0].factor()),str(v[1].factor()))for j,v in enumerate(row)if v[0]],flush=True)
 return out
if __name__=='__main__':run()
