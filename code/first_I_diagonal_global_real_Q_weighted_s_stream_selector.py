"""Bounded finite Schur selector for all-r coefficient equations.
Tail matrices only (<=2m cells);120s each stage/600s total/2GiB.
Finite guide is not a characteristic-zero proof.
"""
import argparse,json,resource,signal,time
from flint import fmpq,nmod_mat,nmod_poly
from first_I_reflected_regular_points import ROOT

def run(budget=24,sv=2,mode='union'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=json.load(open(ROOT/'work/global_real_Q_weighted_s_transposed_source.json'));p=1009;z=nmod_poly([],p);r=nmod_poly([0,1],p)
 def ev(c):q=fmpq(c);return int(q.numerator)%p*pow(int(q.denominator)%p,-1,p)%p
 def dec(row):return{m:nmod_poly([sum(ev(c)*pow(sv,b,p)for aa,b,c in co if aa==a)%p for a in range(max((aa for aa,b,c in co),default=-1)+1)],p)for m,co in row}
 cols=[dec(row)for row in src['actual_columns']];tg=[dec(row)for row in src['actual_targets_P_ell_m']];deg=[max((q.degree()for q in row.values()),default=-1)for row in cols];qq=[[int(cols[15*i].get(j,z)(2))for j in range(70)]for i in range(30)];priority=sorted(range(30),key=lambda i:(src['quadric_r_degree_profile'][i],i));qbasis=set()
 for order in ([priority,list(reversed(priority))]if mode=='union'else[priority]):
  RR,rank=nmod_mat([qq[i]for i in order],p).transpose().rref();qbasis.update(order[next(j for j in range(30)if RR[i,j])]for i in range(rank))
 if mode.startswith('q'):qbasis=set(map(int,mode[1:].split(',')))
 selected=[15*i+j for i in sorted(qbasis)for j in range(15)]+list(range(450,465));variables=sorted([(i,a,0)for i in selected if deg[i]>=0 for a in range(max(budget-deg[i]+1,0))],key=lambda v:(v[1],deg[v[0]],v[0]));ns=len(variables);G=(sv*r-1);U=r*(r-1)*(r+1)*(sv*sv*r-1)*(sv*sv*r+3);factor=G*U;tg=[{m:q*factor for m,q in row.items()}for row in tg];assert max(q.degree()for row in tg for q in row.values())<=budget
 equations={}
 for j,(i,shift,unused)in enumerate(variables):
  for m,q in cols[i].items():
   for a,c in enumerate(q):
    if c:equations.setdefault((m,a+shift),{})[j]=int(c)
 for h,row in enumerate(tg):
  for m,q in row.items():
   for a,c in enumerate(q):
    if c:equations.setdefault((m,a),{})[ns+h]=int(c)
 labels=sorted(equations,key=lambda lab:(len(equations[lab]),lab));free=list(range(ns));piv=[];chosen_eq=[];E=nmod_mat(0,ns+2,p);maxcells=0;bad=[False,False]
 def mat(rows,ncols=0):
  nonlocal maxcells
  if not rows:return nmod_mat(0,ncols,p)
  cells=len(rows)*len(rows[0]);assert cells<=2000000;maxcells=max(maxcells,cells);return nmod_mat(rows,p)
 print('GLOBAL_R_STREAM_INPUT','budget',budget,'Qunion',sorted(qbasis),'variables',ns,'equations',len(labels),'seconds',time.monotonic()-st,flush=True)
 for begin in range(0,len(labels),64):
  signal.alarm(120);ids=list(range(begin,min(begin+64,len(labels))));oldfree=free[:];nf=len(free);allfree=free+[ns,ns+1];BT=mat([[equations[labels[i]].get(j,0)for j in allfree]for i in ids]);N=len(ids)
  if piv:BT-=mat([[equations[labels[i]].get(j,0)for j in piv]for i in ids])*E
  S=mat([[int(BT[i,j])for j in range(nf)]for i in range(N)]);RT,rank=S.transpose().rref();chosen=[next(j for j in range(N)if RT[i,j])for i in range(rank)]
  if rank:
   X,rr=mat([[int(BT[i,j])for j in range(nf+2)]for i in chosen]).rref();assert rr==rank;newp=[next(j for j in range(nf+2)if X[i,j])for i in range(rank)];assert all(j<nf for j in newp);keep=[j for j in range(nf+2)if j not in newp];Y=mat([[int(X[i,j])for j in keep]for i in range(rank)]);oldE=mat([[int(E[i,j])for j in keep]for i in range(len(piv))],len(keep))
   if piv:oldE-=mat([[int(E[i,j])for j in newp]for i in range(len(piv))])*Y
   E=mat([[int(oldE[i,j])for j in range(len(keep))]for i in range(len(piv))]+[[int(Y[i,j])for j in range(len(keep))]for i in range(rank)]);T=mat([[int(BT[i,nf+h])for h in range(2)]for i in range(N)])-mat([[int(BT[i,j])for j in newp]for i in range(N)])*mat([[int(X[i,nf+h])for h in range(2)]for i in range(rank)]);piv.extend(oldfree[j]for j in newp);chosen_eq.extend(ids[i]for i in chosen);free=[oldfree[j]for j in range(nf)if j not in newp]
  else:T=mat([[int(BT[i,nf+h])for h in range(2)]for i in range(N)])
  for h in range(2):bad[h]|=any(T[i,h]for i in range(N))
  if begin%512==0:print('GLOBAL_R_STREAM',begin+N,'rank',len(piv),'free',len(free),'bad',bad,'seconds',time.monotonic()-st,flush=True)
  assert time.monotonic()-st<600
 out={'status':'FINITE_ALL_r_GUIDE_ONLY','budget':budget,'s':sv,'p':p,'mode':mode,'Qbasis':sorted(qbasis),'variables':variables,'source_rank':len(piv),'target_outside_span':bad,'largest_matrix_cells':maxcells,'factor':'physical(rs-1)*s*(s-1)*(s+1)*(r2s-1)*(r2s+3);polynomialvariable=physical_s,coefficientparameter=physical_r'}
 if not any(bad):
  nf=len(free);weights={col:[int(E[i,nf+h])for h in range(2)]for i,col in enumerate(piv)};active=[j for j in piv if any(weights[j])];assert len(active)**2<=2000000;print('GLOBAL_R_STREAM_POSITIVE_SUPPORT',len(active),'seconds',time.monotonic()-st,flush=True)
  chosen=[];cursor=0;width=len(active)
  while cursor<len(chosen_eq):
   take=min(128,len(chosen_eq)-cursor,2000000//width-len(chosen));assert take>0;ids=chosen+chosen_eq[cursor:cursor+take];AA=mat([[equations[labels[i]].get(j,0)for j in active]for i in ids]);RR,rk=AA.transpose().rref();chosen=[ids[next(j for j in range(len(ids))if RR[i,j])]for i in range(rk)];cursor+=take
  assert len(chosen)==len(active)
  for lab in labels:
   for h in range(2):assert(sum(equations[lab].get(j,0)*weights[j][h]for j in active)-equations[lab].get(ns+h,0))%p==0
  out.update(active_variable_indices=active,selected_coefficient_equations=[list(labels[i])for i in chosen],finite_weights=[weights[j]for j in active],all_finite_equations_checked=True)
 out.update(seconds=time.monotonic()-st,largest_matrix_cells=maxcells);signal.alarm(0);(ROOT/f'work/global_real_Q_transposed_s_stream_b{budget}_{mode}_s{sv}_guide.json').write_text(json.dumps(out,indent=2)+'\n');print('GLOBAL_R_STREAM_RESULT','bad',bad,'seconds',out['seconds'],flush=True);return out
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--budget',type=int,default=24);ap.add_argument('--s',type=int,default=2);ap.add_argument('--mode',default='union');a=ap.parse_args();run(a.budget,a.s,a.mode)
