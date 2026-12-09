import sys,json,time,signal,resource
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();a.units.append(a.ratio);z,o=a.Z,a.O;x=json.load(open(ROOT/'work/A_zero_C_equals_u_all_ratio_original_Q_four.json'));Q=[[a.decode(c)for c in row]for row in x['actual_original15Q']];R=[list(row)for row in Q];W=[[o if i==j else z for j in range(15)]for i in range(15)];n,u,C,k=a.C.gens();J=u*u-2*k-1;A=u*u*(n+u*u);B=k*(u*u+1);P=A*J-B;assert Q[0][1]==a.poly(6*u**4*J*J);assert Q[14][1]==a.poly(8*(k+1)*u*P/5);alpha=a.norm(A*A,6*u**4*B*B);beta=a.norm(-5*(A*J+B),8*(k+1)*u*B*B);E=[a.add(a.mul(alpha,v),a.mul(beta,w))for v,w in zip(Q[0],Q[14])];assert E[1]==o;weights=[alpha if i==0 else beta if i==14 else z for i in range(15)];R.append(E);W.append(weights);rank=0;piv=[];cache={}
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
 out={'rank':rank,'actual_pivot_columns':piv,'actual_quadric_rows':[[a.encode(c)for c in row]for row in R],'actual_positive_original15Q_weights':[[a.encode(c)for c in row]for row in W],'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};(ROOT/'work/A_zero_C_equals_u_positive_SF_unit_frame.json').write_text(json.dumps(out,indent=2)+'\n');print('CU_ALLK_Q_UNIT_RESULT',rank,piv,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
 return out

if __name__=="__main__":run()
