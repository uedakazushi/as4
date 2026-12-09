import json,sys,time,resource,signal,itertools
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();a.units.append(a.ratio);z,o=a.Z,a.O;x=json.load(open(ROOT/'work/A_zero_C_zero_nonzero_k_quadric_unit_frame.json'));assert x['rank']==5;columns=[3,6,8,9];original=[[a.decode(row[j])for j in columns]for row in x['actual_quadric_rows'][5:]];weights=[[a.decode(v)for v in row]for row in x['actual_positive_original15Q_weights'][5:]];R=[];W=[]
 for row,ww in zip(original,weights):
  D=a.o
  for p,d in row:D=a.pmul(D,d//D.gcd(d))
  a.unit(D);pp=[a.pmul(p,D//d)for p,d in row];G=a.z
  for p in pp:G=G.gcd(p)
  U=a.o
  if G:
   for f in a.units:
    while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
  sc=a.norm(D,U);R.append([a.mul(v,sc)for v in row]);W.append([a.mul(v,sc)for v in ww])
 rawR=[list(row)for row in R];rank=0;piv=[];cache={}
 def isunit(p):
  key=str(p)
  if key not in cache:
   try:a.unit(p);cache[key]=True
   except AssertionError:cache[key]=False
  return cache[key]
 while rank<4:
  cand=[(len(v[0].to_dict())+len(v[1].to_dict()),j,i)for i in range(rank,10)for j,v in enumerate(R[i])if j not in piv and v[0]and isunit(v[0])]
  if not cand:break
  _,j,i=min(cand);R[i],R[rank]=R[rank],R[i];W[i],W[rank]=W[rank],W[i];iv=a.inv(R[rank][j]);R[rank]=[a.mul(v,iv)for v in R[rank]];W[rank]=[a.mul(v,iv)for v in W[rank]]
  for i in range(10):
   if i==rank or not R[i][j][0]:continue
   v=R[i][j];R[i]=[a.sub(c,a.mul(v,d))for c,d in zip(R[i],R[rank])];W[i]=[a.sub(c,a.mul(v,d))for c,d in zip(W[i],W[rank])]
  piv.append(j);rank+=1;print('C0_NONZERO_K_AS_LINEAR_UNIT_PIVOT',rank,j,'products',a.products,'degree',a.maxdegrees,'seconds',time.monotonic()-st,flush=True)
 q=json.load(open(ROOT/'work/A_zero_C_zero_all_ratio_original_Q_four.json'));Q=[[a.decode(v)for v in row]for row in q['actual_original15Q']]
 for i in range(10):
  for j in range(10):assert a.total(a.mul(W[i][h],Q[h][j])for h in range(15))==(R[i][columns.index(j)]if j in columns else z)
 out={'status':'ACTUAL_C0_OTHER_NONZERO_K_AS_LINEAR_CONSEQUENCES','actual_original_linear_rows':[[a.encode(v)for v in row]for row in rawR],'rank':rank,'actual_pivot_columns':piv,'actual_linear_rows':[[a.encode(v)for v in row]for row in R],'actual_positive_original15Q_blinear_weights':[[a.encode(v)for v in row]for row in W],'all100_original_Q_blinear_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};(ROOT/'work/A_zero_C_zero_nonzero_k_AS_linear.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_C0_NONZERO_K_AS_LINEAR',rank,piv,a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True)
 return out

if __name__=="__main__":run()
