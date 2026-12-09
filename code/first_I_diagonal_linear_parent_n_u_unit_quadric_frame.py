"""Working-unit Gaussian frame of the actual rational-parent original15Q."""
import argparse,itertools,json,resource,signal,time
from flint import fmpq
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_linear_parent_n_u_polynomial_source import NUArithmetic

def run(open_n1=False):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=NUArithmetic();z,o=a.Z,a.O
 if open_n1:a.units.append(a.h-1)
 x=json.load(open(ROOT/'work/linear_parent_n_u_original_Q_source.json'));mons=[tuple(v.count(j)for j in range(5))for v in itertools.combinations_with_replacement(range(5),2)];original=[]
 for row in x['actual_Q_rows']:
  p={tuple(m):a.C.from_dict({(n,u):fmpq(q)for n,u,q in co})for m,co in row};original.append([a.poly(p.get(m,a.z))for m in mons])
 N=len(original);R=[list(row)for row in original];W=[[o if i==j else z for j in range(N)]for i in range(N)];piv=[];rank=0;cache={};records=[]
 def isunit(p):
  key=str(p)
  if key not in cache:
   try:a.unit(p);cache[key]=True
   except AssertionError:cache[key]=False
  return cache[key]
 while rank<min(N,len(mons)):
  candidates=[]
  for i in range(rank,N):
   for j in range(len(mons)):
    if j in piv or not R[i][j][0]:continue
    n,d=R[i][j]
    if isunit(n):candidates.append(((len(n.to_dict())+len(d.to_dict()),max(map(int,n.degrees())),j,i),i,j))
  if not candidates:break
  _,i,j=min(candidates);R[rank],R[i]=R[i],R[rank];W[rank],W[i]=W[i],W[rank];value=R[rank][j];records.append({'phase_monomial':list(mons[j]),'actual_unit_pivot':a.encode(value)});inv=a.inv(value);R[rank]=[a.mul(v,inv)for v in R[rank]];W[rank]=[a.mul(v,inv)for v in W[rank]]
  for i in range(N):
   if i==rank or not R[i][j][0]:continue
   value=R[i][j];R[i]=[a.sub(v,a.mul(value,w))for v,w in zip(R[i],R[rank])];W[i]=[a.sub(v,a.mul(value,w))for v,w in zip(W[i],W[rank])]
  piv.append(j);rank+=1;print('LINEAR_N_U_ORIGINAL_Q_UNIT_PIVOT',rank,mons[j],'products',a.products,'degrees',a.maxdegrees,'seconds',time.monotonic()-st,flush=True)
 for i in range(rank):
  for j in range(len(mons)):assert a.total(a.mul(W[i][k],original[k][j])for k in range(N))==R[i][j]
 remaining=[i for i in range(rank,N)if any(v[0]for v in R[i])]
 if not remaining:
  for i,row in enumerate(original):
   for j in range(len(mons)):assert a.total(a.mul(row[piv[k]],R[k][j])for k in range(rank))==row[j],('ALL225_ORIGINAL_Q_REVERSE_FRAME',i,j)
 for row in W[:rank]:
  for v in row:a.unit(v[1])
 out={'status':'FULL_WORKINGUNIT_ORIGINAL_Q_FRAME'if not remaining else'PARTIAL_WORKINGUNIT_ORIGINAL_Q_FRAME','completed_n1_stratum_inverted':open_n1,'actual_phase_monomials':list(map(list,mons)),'rank':rank,'actual_pivot_columns':piv,'actual_pivot_records':records,'actual_quadric_frame':[[a.encode(v)for v in row]for row in R[:rank]],'actual_positive_original15Q_weights':[[a.encode(v)for v in row]for row in W[:rank]],'actual_remaining_quadric_rows':[[a.encode(v)for v in R[i]]for i in remaining],'actual_remaining_positive_original15Q_weights':[[a.encode(v)for v in W[i]]for i in remaining],'remaining_original_row_indices':remaining,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/('work/linear_parent_n_u_unit_quadric_frame_open_n1.json'if open_n1 else'work/linear_parent_n_u_unit_quadric_frame.json')).write_text(json.dumps(out,indent=2)+'\n');print('LINEAR_N_U_QUADRIC_FRAME_RESULT','rank',rank,'remaining',remaining,'products',a.products,'degrees',a.maxdegrees,'seconds',out['seconds'],flush=True);return out
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--open-n1',action='store_true');args=ap.parse_args();run(args.open_n1)
