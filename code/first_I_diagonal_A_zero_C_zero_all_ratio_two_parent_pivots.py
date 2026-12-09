"""Two explicit parent unit pivots at C=0 for ALL k^2!=1.
The ratio k=0 is already excluded177; no k inverse is used here.
"""
import json,itertools,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();z,o=a.Z,a.O;x=json.load(open(ROOT/'work/parent_A_zero_seven_beta_Q_source.json'))
 def spec(c):
  def pp(p):return a.C.from_dict({m:v for m,v in p.to_dict().items()if not m[2]})
  p,d=a.decode(c);return a.norm(pp(p),pp(d))
 L=[[spec(c)for c in row]for row in x['actual_necessary_linear_parent_rows']];S=[a.add(v,w)for v,w in zip(L[0],L[2])];R=[list(L[1]),S,list(L[0]),list(L[2])];W=[[z,o,z],[o,z,o],[o,z,z],[z,z,o]];piv=[0,6]
 for rank,j in enumerate(piv):
  a.unit(R[rank][j][0]);a.unit(R[rank][j][1]);iv=a.inv(R[rank][j]);R[rank]=[a.mul(v,iv)for v in R[rank]];W[rank]=[a.mul(v,iv)for v in W[rank]]
  for i in range(4):
   if i==rank or not R[i][j][0]:continue
   v=R[i][j];R[i]=[a.sub(c,a.mul(v,d))for c,d in zip(R[i],R[rank])];W[i]=[a.sub(c,a.mul(v,d))for c,d in zip(W[i],W[rank])]
 for i,j in itertools.product(range(4),range(7)):assert a.total(a.mul(W[i][h],L[h][j])for h in range(3))==R[i][j]
 out={'status':'ALL_CLOSED_C_ZERO_OTHER_RATIOS_TWO_PARENT_UNIT_PIVOTS','actual_pivot_columns':piv,'actual_original_three_parent_rows':[[a.encode(c)for c in row]for row in L],'actual_reduced_parent_rows':[[a.encode(c)for c in row]for row in R],'actual_positive_parent_weights':[[a.encode(c)for c in row]for row in W],'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/A_zero_C_zero_all_ratio_two_parent_pivots.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_C_ZERO_ALL_RATIOS_TWO_PARENT_PIVOTS',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True)
 for j,v in enumerate(R[2]):
  if v[0]:print('RESIDUAL',j,str(v[0].factor())[:1800],str(v[1].factor())[:300],flush=True)
 return out
if __name__=='__main__':run()
