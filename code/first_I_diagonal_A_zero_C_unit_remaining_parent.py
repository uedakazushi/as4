"""New A0,C!=0 parent preconditioning after the completed e=d,kappa0 stratum.
Keep k=0 and k=+-i; only C and the existing k+-1 are localized.
"""
import json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run(open_u_minus_C=False):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();a.units.append(a.parentC);z,o=a.Z,a.O;n,u,C,k=a.C.gens();x=json.load(open(ROOT/'work/parent_A_zero_seven_beta_Q_source.json'));original=[[a.decode(c)for c in row]for row in x['actual_necessary_linear_parent_rows']];E=[a.sub(c,a.mul(a.poly(C*(k+2)),d))for c,d in zip(original[1],original[0])];EW=[a.poly(-C*(k+2)),o,z];a.unit(E[1][0]);a.unit(E[1][1]);R=[E]+[list(row)for row in original];W=[EW]+[[o if i==j else z for j in range(3)]for i in range(3)];rank=0;piv=[]
 if open_u_minus_C:
  a.units.append(u-C);R.append([a.add(c,d)for c,d in zip(original[0],original[2])]);W.append([o,z,o])
 while rank<3:
  cand=[]
  for i in range(rank,len(R)):
   for j,v in enumerate(R[i]):
    if j in piv or not v[0]:continue
    try:a.unit(v[0]);a.unit(v[1]);cand.append((0 if rank==0 and j==1 else 1,len(v[0].to_dict())+len(v[1].to_dict()),j,i))
    except AssertionError:pass
  if not cand:break
  _,_,j,i=min(cand);R[i],R[rank]=R[rank],R[i];W[i],W[rank]=W[rank],W[i];iv=a.inv(R[rank][j]);R[rank]=[a.mul(c,iv)for c in R[rank]];W[rank]=[a.mul(c,iv)for c in W[rank]]
  for i in range(len(R)):
   if i==rank or not R[i][j][0]:continue
   v=R[i][j];R[i]=[a.sub(c,a.mul(v,d))for c,d in zip(R[i],R[rank])];W[i]=[a.sub(c,a.mul(v,d))for c,d in zip(W[i],W[rank])]
  piv.append(j);rank+=1;print('A0_CUNIT_REMAINING_PARENT_UNIT_PIVOT',rank,j,'products',a.products,'degrees',a.maxdegrees,'seconds',time.monotonic()-st,flush=True)
 for i in range(len(R)):
  for j in range(7):assert a.total(a.mul(W[i][h],original[h][j])for h in range(3))==R[i][j]
 rem=[i for i in range(rank,len(R))if any(c[0]for c in R[i])];free=[j for j in range(7)if j not in piv];N=[[o if i==j else z for j in free]for i in range(7)]
 for i,p in enumerate(piv):N[p]=[a.neg(R[i][j])for j in free]
 if not rem:
  for i in range(3):
   for h in range(len(free)):assert a.total(a.mul(original[i][j],N[j][h])for j in range(7))==z
 out={'status':'ALL_CLOSED_C_UNIT_FULL_FOUR_KERNEL'if not rem else'PARTIAL_C_UNIT_PARENT_REDUCTION_REMAINING_ROWS_RETAINED','declared_workingunits':list(map(str,a.units)),'actual_positive_initial_pivot_row':list(map(a.encode,E)),'actual_initial_pivot_unit':a.encode(E[1]),'rank':rank,'actual_pivot_columns':piv,'actual_remaining_rows':[[a.encode(v)for v in R[i]]for i in rem],'actual_reduced_rows':[[a.encode(v)for v in row]for row in R],'actual_positive_original_three_parent_weights':[[a.encode(v)for v in row]for row in W],'actual_seven_from_remaining_free_source':[[a.encode(v)for v in row]for row in N],'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/('work/A_zero_C_unit_remaining_parent'+('_open_u_minus_C'if open_u_minus_C else'')+'.json')).write_text(json.dumps(out,indent=2)+'\n');print('A0_CUNIT_PARENT_RESULT',out['status'],'rank',rank,'remaining',len(rem),'products',a.products,'degrees',a.maxdegrees,'seconds',out['seconds'],flush=True);return out
if __name__=='__main__':
 import argparse
 ap=argparse.ArgumentParser();ap.add_argument('--open-u-minus-C',action='store_true');args=ap.parse_args();run(args.open_u_minus_C)
