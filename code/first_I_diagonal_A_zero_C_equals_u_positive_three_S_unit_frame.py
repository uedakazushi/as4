import sys,json,time,signal,resource
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();a.units.append(a.ratio);z,o=a.Z,a.O;x=json.load(open(ROOT/'work/A_zero_C_equals_u_all_ratio_original_Q_four.json'));Q=[[a.decode(c)for c in row]for row in x['actual_original15Q']];src=json.load(open(ROOT/'work/A_zero_C_equals_u_positive_SF_SG_unit_frame.json'));R=[[a.decode(v)for v in row]for row in src['actual_quadric_rows']];W=[[a.decode(v)for v in row]for row in src['actual_positive_original15Q_weights']];n,u,C,k=a.C.gens();q=k*k+2*k-1;h=3*k*k-1;B=(u*u+1)*(k+1)**2*(u*u-1)**2;assert R[2][3]==a.poly(2*B*q);assert R[6][3]==a.poly(-4*u*u*(u*u-1)*B*h/5);assert (9*k+3)*q-(3*k+7)*h==4;alpha=a.norm(9*k+3,8*B);beta=a.norm(5*(3*k+7),16*u*u*(u*u-1)*B);E=[a.add(a.mul(alpha,v),a.mul(beta,w))for v,w in zip(R[2],R[6])];weights=[a.add(a.mul(alpha,v),a.mul(beta,w))for v,w in zip(W[2],W[6])];assert E[3]==o and E[1]==E[2]==z;R.append(E);W.append(weights);rank=0;piv=[];cache={}
 def isunit(p):
  key=str(p)
  if key not in cache:
   try:a.unit(p);cache[key]=True
   except AssertionError:cache[key]=False
  return cache[key]
 while rank<10:
  cand=[]
  for i in range(rank,len(R)):
   for j,v in enumerate(R[i]):
    if j not in piv and v[0]and isunit(v[0]):cand.append((len(v[0].to_dict())+len(v[1].to_dict()),j,i))
  if not cand:break
  _,j,i=min(cand);R[i],R[rank]=R[rank],R[i];W[i],W[rank]=W[rank],W[i];iv=a.inv(R[rank][j]);R[rank]=[a.mul(c,iv)for c in R[rank]];W[rank]=[a.mul(c,iv)for c in W[rank]]
  for i in range(len(R)):
   if i==rank or not R[i][j][0]:continue
   v=R[i][j];R[i]=[a.sub(c,a.mul(v,d))for c,d in zip(R[i],R[rank])];W[i]=[a.sub(c,a.mul(v,d))for c,d in zip(W[i],W[rank])]
  piv.append(j);rank+=1;print('CU_ALLK_Q_UNIT_PIVOT',rank,j,'products',a.products,'degree',a.maxdegrees,'seconds',time.monotonic()-st,flush=True)
 for i in range(len(R)):
  signal.alarm(120)
  for j in range(10):assert a.total(a.mul(W[i][h],Q[h][j])for h in range(15))==R[i][j]
 out={'rank':rank,'actual_pivot_columns':piv,'actual_quadric_rows':[[a.encode(c)for c in row]for row in R],'actual_positive_original15Q_weights':[[a.encode(c)for c in row]for row in W],'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};(ROOT/'work/A_zero_C_equals_u_positive_three_S_unit_frame.json').write_text(json.dumps(out,indent=2)+'\n');print('CU_ALLK_Q_UNIT_RESULT',rank,piv,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
 return out

if __name__=="__main__":run()
