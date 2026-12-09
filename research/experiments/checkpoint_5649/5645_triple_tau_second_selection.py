from pathlib import Path
import sys,time,json,itertools
sys.path.insert(0,'code')
from first_I_triple_cubic_finite_open_exclusion import build_triple_tau_original_model
from flint import fmpq,nmod_poly,nmod_mat
import sympy as S
st=time.monotonic();m=build_triple_tau_original_model('.');sources=m['normalized_sources'];PP=m['normalized_P'];tc=m['tc'];polys=sources+[PP*tc.gen(j)for j in range(12)];mons=sorted({ex[:12]for q in polys for ex in q.monoms()});wh={ex:i for i,ex in enumerate(mons)};factors=json.load(open('work/5644_triple_curve_exception_factors.json'))['factors'];big=next(q for q in factors if q['degree']==50);other=next(q for q in factors if q['degree']==11);attempts=[];found=False
for p in map(int,S.primerange(193,2000)):
 def rat(v):v=fmpq(v);return int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)%p
 try:qb=nmod_poly([rat(c)for c in big['coefficients']],p);qo=nmod_poly([rat(c)for c in other['coefficients']],p);ex=[nmod_poly([rat(c)for c in q['coefficients']],p)for q in factors if q['degree']!=50]
 except(ZeroDivisionError,ValueError):continue
 roots=[int(a)for a,e in qb.roots()if int(e)==1 and all(v(int(a))!=0 for v in ex)]
 if not roots:continue
 def evaluated(at):
  rows=[]
  for q in sources:
   row=[0]*len(mons)
   for e,c in q.to_dict().items():row[wh[e[:12]]]=(row[wh[e[:12]]]+rat(c)*pow(at,int(e[12]),p))%p
   rows.append(row)
  return nmod_mat(rows,p)
 at=roots[0];A=evaluated(at);R,r=A.rref();attempts.append({'prime':p,'tau':at,'source_rank':r});print('AA2_Q50_DISCOVERY',p,at,r,time.monotonic()-st,flush=True)
 if r!=1122:
  if len(attempts)>=6:break
  continue
 monrows=[next(j for j in range(R.ncols())if R[i,j])for i in range(r)];T,rt=A.transpose().rref();cols=[next(j for j in range(T.ncols())if T[i,j])for i in range(rt)];assert rt==r;minor=nmod_mat([[A[j,i]for j in cols]for i in monrows],p);det=int(minor.det());assert det
 q11checks=[]
 for kap,e in qo.roots():
  kap=int(kap)
  if int(e)!=1:continue
  AA=evaluated(kap);dd=int(nmod_mat([[AA[j,i]for j in cols]for i in monrows],p).det());q11checks.append({'tau':kap,'det':dd})
  if dd:break
 report={'status':'DISCOVERY_SECOND_SELECTED_SQUARE_POSITIVE_AT_Q50_NOT_GENERIC_MEMBERSHIP_YET','prime':p,'q50_tau':at,'q50_det':det,'q50_factor_key':big['key'],'q11_checks':q11checks,'source_rank_modp':r,'selected_source_columns':cols,'selected_monomial_rows':monrows,'nonzero_monomial_rows':len(mons),'attempts':attempts,'seconds':time.monotonic()-st};Path('work/5645_triple_tau_second_selection.json').write_text(json.dumps(report,indent=2)+'\n');print('SECOND_SELECTED_SQUARE_READY_Q50_UNIT',len(cols),'Q11',q11checks,time.monotonic()-st,flush=True);found=True;break
if not found:raise AssertionError(('NO_SECOND_BASIS_ON_Q50',attempts))
