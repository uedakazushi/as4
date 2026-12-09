from pathlib import Path
exec(Path('work/5645_triple_tau_second_selection.py').read_text().split('attempts=[];found=False')[0])
import random
old=json.load(open('work/5645_triple_tau_second_selection.json'));p=old['prime'];a=old['q50_tau'];b=next(q['tau']for q in old['q11_checks']);r=1122
rat=lambda v:int(fmpq(v).numerator)%p*pow(int(fmpq(v).denominator)%p,-1,p)%p
def evaluated(at):
 rows=[]
 for q in sources:
  row=[0]*len(mons)
  for e,c in q.to_dict().items():row[wh[e[:12]]]=(row[wh[e[:12]]]+rat(c)*pow(at,int(e[12]),p))%p
  rows.append(row)
 return nmod_mat(rows,p)
A=evaluated(a);B=evaluated(b);rb=B.rank();print('DUAL_SOURCE_RANKS',a,A.rank(),b,rb,time.monotonic()-st,flush=True)
if rb!=r:raise AssertionError(('Q11_MODULAR_SOURCE_RANK_DROP',rb))
weights=[0,1,0,1,1,0,1,0,1,0,0,1];degrees=[int(q.degrees()[12])for q in sources]
for seed in range(1,6):
 rng=random.Random(seed);sourceorder=list(range(1665));rng.shuffle(sourceorder);sourceorder.sort(key=lambda i:(i>=1170,degrees[i]));monorder=list(range(len(mons)));rng.shuffle(monorder);monorder.sort(key=lambda k:sum(int(e)*w for e,w in zip(mons[k],weights)))
 Ap=nmod_mat([[A[i,j]for j in monorder]for i in sourceorder],p);R,rr=Ap.rref();moncols=[monorder[next(j for j in range(R.ncols())if R[i,j])]for i in range(rr)];T,rt=Ap.transpose().rref();srcs=[sourceorder[next(j for j in range(T.ncols())if T[i,j])]for i in range(rt)];assert rr==rt==r
 da=int(nmod_mat([[A[j,i]for j in srcs]for i in moncols],p).det());db=int(nmod_mat([[B[j,i]for j in srcs]for i in moncols],p).det());print('DUAL_BASIS_TRIAL',seed,da,db,time.monotonic()-st,flush=True)
 if da and db:
  report={'status':'DISCOVERY_SECOND_SELECTED_SQUARE_POSITIVE_AT_Q50_AND_Q11_NOT_GENERIC_MEMBERSHIP_YET','prime':p,'q50_tau':a,'q50_det':da,'q11_tau':b,'q11_det':db,'seed':seed,'selected_source_columns':srcs,'selected_monomial_rows':moncols,'nonzero_monomial_rows':len(mons),'seconds':time.monotonic()-st};Path('work/5646_triple_tau_dual_selection.json').write_text(json.dumps(report,indent=2)+'\n');print('POSITIVE_DUAL_BASIS_READY',time.monotonic()-st,flush=True);break
else:raise AssertionError('NO_DUAL_SELECTED_BASIS_IN_FIVE_TRIALS')
