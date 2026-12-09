from pathlib import Path
import json,sys,time,itertools,math
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx,nmod_poly,nmod_mat
sys.path.insert(0,'code');sys.path.insert(0,'work');from importlib import import_module
build_double_cubic_point_model=lambda root:import_module('5793_fixed_xy_original_model').build_fixed_xy_original_model(root,-1,-1)
st=time.monotonic();m=build_double_cubic_point_model('.');L=[[fmpq_poly([fmpq(c)for c in p])for p in row]for row in json.load(open('work/5808_minusone_regular_five_rows.json'))['polynomial_rows']];factors=json.load(open('work/5840_minusone_second_membership_and_exceptions.json'))['factors'];cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(7)));W=cx.gens();z=cx.constant(0);mons=sorted({tuple(w.count(i)for i in range(7))for w in itertools.combinations_with_replacement(range(7),4)});wh={ex:i for i,ex in enumerate(mons)};ixs=[i for i,ix in enumerate(itertools.combinations(range(12),8))if set(range(6))<=set(ix)];orig=m['normalized_Q']+[m['normalized_sources'][1170+i]for i in ixs];records=[]
for fi,fac in enumerate(factors):
 cs=[fmpq(v)for v in fac['coefficients']]
 if len(cs)==2 and-cs[0]/cs[1]in[0,2,4]:records.append({'factor_index':fi,'coefficients':fac['coefficients'],'skipped_reason':'tau0/tau2/tau4 handled separately or outside domain'});continue
 den=math.lcm(*(int(c.denominator)for c in cs));ics=[int(c*den)for c in cs];g=math.gcd(*ics);ics=[v//g for v in ics];prime=1009;attempts=[];success=None
 for trial in range(70):
  if ics[-1]%prime==0:prime=int(S.nextprime(prime));continue
  _,fs=nmod_poly([v%prime for v in ics],prime).factor();roots=[-int(f[0])*pow(int(f[1]),-1,prime)%prime for f,e in fs if f.degree()==1]
  if not roots:prime=int(S.nextprime(prime));continue
  at=roots[0]
  def md(c):return int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
  lv=[[p(at)for p in row]for row in L];LR,lr=nmod_mat([[md(c)for c in row]for row in lv],prime).rref();assert lr==5;pv=[next(j for j in range(12)if LR[i,j])for i in range(5)];free=[j for j in range(12)if j not in pv];AA=fmpq_mat([[lv[i][j]for j in pv]for i in range(5)]);BB=fmpq_mat([[lv[i][j]for j in free]for i in range(5)]);X=AA.solve(BB);images=[None]*12
  for j,k in enumerate(free):images[k]=W[j]
  for i,k in enumerate(pv):images[k]=-sum((X[i,j]*W[j]for j in range(7)),z)
  pols=[p.compose(*(images+[cx.constant(at)]))for p in orig];sources=[q*W[i]*W[j]for q in pols[:15]for i in range(7)for j in range(i,7)]+pols[15:];arr=[]
  for q in sources:
   row=[0]*210
   for ex,c in q.to_dict().items():row[wh[ex]]=md(c)
   arr.append(row)
  AM=nmod_mat(arr,prime);R,rk=AM.rref();attempts.append({'prime':prime,'tau_root':at,'rank':rk});print('CLOSED_SECOND_LINEAR_RANK',fi,'degree',fac['degree'],prime,at,rk,time.monotonic()-st,flush=True)
  if rk==192:
   RT,rt=AM.transpose().rref();cc=[next(j for j in range(435)if RT[i,j])for i in range(rt)];mr=[next(j for j in range(210)if R[i,j])for i in range(rk)];success={'prime':prime,'tau_root':at,'rank':rk,'regular5L_pivot_columns':pv,'regular5L_free_columns':free,'source_columns':cc,'monomial_rows':mr};break
  if len(attempts)>=3:break
  prime=int(S.nextprime(prime))
 records.append({'factor_index':fi,'primitive_integer_coefficients':list(map(str,ics)),'degree':fac['degree'],'positive_full_rank_witness':success,'attempts':attempts});Path('work/5841_minusone_second_closed_positive_rank.json').write_text(json.dumps({'status':'POSITIVE_CLOSED_SECOND_LINEAR_RANK_COVER_IN_PROGRESS','records':records,'seconds':time.monotonic()-st},indent=2)+'\n')
print('SECOND_LINEAR_FACTOR_PROFILE_COMPLETE','uncovered',[r['factor_index']for r in records if'positive_full_rank_witness'in r and r['positive_full_rank_witness']is None],time.monotonic()-st,flush=True)
