"""Finite guide only: all r coefficients retained, s specialized.
Bounded source weights give a QQ(s) matrix; no charzero implication claimed.
Everydense matrix <=2m cells;120s/stage,600swhole,2GiB.
"""
import argparse,json,resource,signal,time
from flint import fmpq,nmod_mat,nmod_poly
from first_I_reflected_regular_points import ROOT

def run(budget=17,target_unit=1,mode='basis',sv=4):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=json.load(open(ROOT/'work/global_real_Q_weighted_r_actual_source.json'));p=1009
 def ev(c):q=fmpq(c);return int(q.numerator)%p*pow(int(q.denominator)%p,-1,p)%p
 def dec(row):return{m:nmod_poly([sum(ev(c)*pow(sv,b,p)for aa,b,c in co if aa==a)%p for a in range(max((aa for aa,b,c in co),default=-1)+1)],p)for m,co in row}
 cols=[dec(row)for row in src['actual_columns']];tg=[dec(row)for row in src['actual_targets_P_ell_m']];degree=[max((q.degree()for q in row.values()),default=-1)for row in cols];quadprofile=src['quadric_r_degree_profile'];m4=src['phase4_monomials'];m2=[tuple(m4[j][k]-(2 if k==0 else 0)for k in range(5))for j in []]
 # All Q rows' first phase-multiple is xi0^2, so the 15 nonzero coefficient slots suffice.
 qeval=[[int(cols[15*i].get(j,nmod_poly([],p))(2))for j in range(70)]for i in range(30)];priority=sorted(range(30),key=lambda i:(quadprofile[i],i));RR,qr=nmod_mat([qeval[i]for i in priority],p).transpose().rref();qbasis=[priority[next(j for j in range(30)if RR[i,j])]for i in range(qr)]
 if mode=='all':selected=list(range(465))
 elif mode=='basis':selected=[15*i+j for i in qbasis for j in range(15)]+list(range(450,465))
 elif mode=='union':
  RR,rk=nmod_mat([qeval[i]for i in reversed(priority)],p).transpose().rref();rev=list(reversed(priority));qbasis=sorted(set(qbasis+[rev[next(j for j in range(30)if RR[i,j])]for i in range(rk)]));selected=[15*i+j for i in qbasis for j in range(15)]+list(range(450,465))
 else:raise ValueError(mode)
 # G's nonunit curves will be closed separately; additional factors are baseunits.
 r=nmod_poly([0,1],p);D=sv*r*r-1;R3=D+4;G=(r-1)*(sv*r-1);unit=[nmod_poly([1],p),r*D,r*D*R3][target_unit];factor=G*unit;tg=[{m:q*factor for m,q in row.items()}for row in tg];maxT=max(q.degree()for row in tg for q in row.values());variables=[(i,a,0)for i in selected if degree[i]>=0 for a in range(max(budget-degree[i]+1,0))];ns=len(variables);labels=[(j,a)for j in range(70)for a in range(budget+1)];nq=len(labels);print('GLOBAL_WEIGHTED_PREFLIGHT','Qbasis',qbasis,'Qrank',qr,'budget',budget,'target_unit',target_unit,'targetdeg',maxT,'variables',ns,'equations',nq,'cells',nq*(ns+2),'seconds',time.monotonic()-st,flush=True)
 assert maxT<=budget and nq*(ns+2)<=2000000;matrix=[]
 for m,a in labels:matrix.append([int(cols[i].get(m,nmod_poly([],p))[a-sh])if a>=sh else 0 for i,sh,unused in variables]+[int(row.get(m,nmod_poly([],p))[a])for row in tg])
 A=nmod_mat(matrix,p);R,rank=A.rref();pivot=[next(j for j in range(ns+2)if R[i,j])for i in range(rank)];targetpiv=[j for j in pivot if j>=ns];out={'status':'FINITE_GUIDE_ONLY_NO_CHARACTERISTIC_ZERO_CLAIM','budget':budget,'target_unit':target_unit,'mode':mode,'s':sv,'p':p,'Qbasis':qbasis,'Qrank':qr,'variables':variables,'rank':rank-len(targetpiv),'target_pivots':targetpiv,'largest_matrix_cells':nq*(ns+2),'seconds':time.monotonic()-st}
 if not targetpiv:
  weights={pivot[i]:[int(R[i,ns+h])for h in range(2)]for i in range(rank)};active=[j for j,v in weights.items()if any(v)];print('GLOBAL_FINITE_MEMBERSHIP_PASS','rank',rank,'active',len(active),'seconds',time.monotonic()-st,flush=True);assert len(active)**2<=2000000
  AA=nmod_mat([[matrix[e][j]for e in range(nq)]for j in active],p);RR,rk=AA.rref();eq=[next(j for j in range(nq)if RR[i,j])for i in range(rk)];assert rk==len(active);out.update(active_variable_indices=active,selected_coefficient_equations=[[labels[e][0],labels[e][1]]for e in eq],finite_weights=[weights[j]for j in active])
  # Independently verify every retained r/phase equation at this finite s.
  for e in range(nq):
   for h in range(2):assert(sum(matrix[e][j]*weights[j][h]for j in active)-matrix[e][ns+h])%p==0
  out['all_finite_equations_checked']=True
 else:print('GLOBAL_FINITE_TARGETS_OUTSIDE_BUDGET','target_pivots',targetpiv,'seconds',time.monotonic()-st,flush=True)
 out['seconds']=time.monotonic()-st;(ROOT/f'work/global_real_Q_weighted_r_b{budget}_u{target_unit}_{mode}_s{sv}_guide.json').write_text(json.dumps(out,indent=2)+'\n');signal.alarm(0);assert out['seconds']<600;return out
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--budget',type=int,default=17);ap.add_argument('--unit',type=int,default=1);ap.add_argument('--mode',default='basis');ap.add_argument('--s',type=int,default=4);a=ap.parse_args();run(a.budget,a.unit,a.mode,a.s)
