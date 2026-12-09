"""Finite-field degree guide only, never an AS proof."""
import json,resource,signal,time
from flint import nmod_mat,fmpq
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic
from first_I_diagonal_parent_A_zero_beta_square_positive_replay import source

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));p=1009;a=AZeroArithmetic();x=json.load(open(ROOT/'work/parent_A_zero_seven_beta_Q_source.json'));rows,labels,target=source(a,x)
 def ev(poly):
  out={}
  for m,q in poly.to_dict().items():
   c=int(q.numerator)*pow(int(q.denominator)%p,-1,p)*pow(2,m[0],p)*pow(3,m[1],p)%p;at=(m[2],m[3]);out[at]=(out.get(at,0)+c)%p
  return {m:c for m,c in out.items()if c}
 rr=[[ev(v[0])for v in row]for row in rows];records=[];success=None
 for dc,dk in ((0,0),(0,2),(1,2),(1,4),(2,4),(2,6)):
  wc=[(i,j)for i in range(dc+1)for j in range(dk+1)];index=sorted({(h,i+I,j+J)for row in rr for h,co in enumerate(row)for i,j in co for I,J in wc}|{(target,0,2*e)for e in range(4)});ix={m:j for j,m in enumerate(index)};nr=len(index);nc=36*len(wc);assert nr*(nc+3)<=2000000;mat=[[0]*(nc+3)for _ in range(nr)]
  for q,row in enumerate(rr):
   for c,(I,J)in enumerate(wc):
    for h,co in enumerate(row):
     for (i,j),v in co.items():mat[ix[h,i+I,j+J]][q*len(wc)+c]=v
  # Solve simultaneously for cleared targets (k^2-1)^e, e=0,1,2.
  for e in range(3):
   import math
   for q in range(e+1):mat[ix[target,0,2*q]][nc+e]=(-1)**(e-q)*math.comb(e,q)%p
  R,rank=nmod_mat(mat,p).rref();piv=[]
  for r in range(nr):
   at=next((j for j in range(nc)if R[r,j]),None)
   if at is not None:piv.append((r,at))
  found=[]
  for e in range(3):
   good=all(not R[r,nc+e]for r in range(nr)if not any(R[r,j]for j in range(nc)))
   if good:
    weights=[[int(R[r,nc+e])if j==at else 0 for j in range(nc)]for r,at in []] # constructed below
    ww=[0]*nc
    for r,at in piv:ww[at]=int(R[r,nc+e])
    # Direct finite multiplication is the actual consistency check.
    assert all(sum(mat[r][j]*ww[j]for j in range(nc))%p==mat[r][nc+e]for r in range(nr));found.append(e)
    if success is None:success={'degree_C':dc,'degree_k':dk,'cleared_target_power':e,'weight_monomials':wc,'weights':ww,'pivots':piv,'coefficient_rows':index,'matrix_size':[nr,nc]}
  rec={'degree_C':dc,'degree_k':dk,'matrix_size':[nr,nc],'rank':int(rank),'found_target_powers':found};records.append(rec);print('A0_FINITE_LOW_WEIGHT',rec,'seconds',time.monotonic()-st,flush=True)
  if success:break
 out={'status':'FINITE_GUIDE_ONLY_NOT_AN_AS_PROOF','prime':p,'n':2,'u':3,'records':records,'first_success':success,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/parent_A_zero_low_weight_finite_guide.json').write_text(json.dumps(out,indent=2)+'\n');return out
if __name__=='__main__':run()
