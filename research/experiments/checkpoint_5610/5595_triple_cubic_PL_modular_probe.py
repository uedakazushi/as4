from pathlib import Path
import sys,json,itertools,functools,time
sys.path.insert(0,'code')
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));quad=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('t',));old=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));variables=ctx.gens();v=variables[:12];t=variables[12];zero=ctx.constant(0);one=ctx.constant(1);images=list(v)+[ctx.constant(3),ctx.constant(3),t]
def poly(s):return fmpq_mpoly(s,old).compose(*images)
N=[[poly(c)for c in row]for row in family['global_kernel_numerator']];C=[[zero]*12 for _ in range(12)]
for row,(i,j)in enumerate(itertools.combinations(range(12),2)):C[i][j]=sum((N[row][k]*v[k]for k in range(12)),zero);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
Q=[poly(s)for s in quad['known_six_quadrics']+[r['quadric']for r in quad['records']]+[quad['reflected_quadric']]];P=pf(tuple(range(6)));L=[sum((poly(c)*v[j]for j,c in enumerate(row)),zero)for row in family['linear_rows']]
sources=[q*v[i]*v[j]for q in Q for i in range(12)for j in range(i,12)]+[pf(ix)for ix in itertools.combinations(range(12),8)];targets=[P*q for q in L];assert len(sources)==1665
mons=sorted(set(ex[:12]for a in sources+targets for ex in a.monoms()));where={mon:i for i,mon in enumerate(mons)};print('SOURCE_1665_READY',len(mons),time.monotonic()-st,flush=True)
records=[];p=1009
for at in [0,1,3,5,7]:
 def ev(a):
  row=[0]*len(mons)
  for ex,c in a.to_dict().items():row[where[ex[:12]]]=(row[where[ex[:12]]]+int(c.numerator)*pow(int(c.denominator),-1,p)*pow(at,int(ex[12]),p))%p
  return row
 rows=[ev(a)for a in sources];r=nmod_mat(rows,p).rank();rs=[nmod_mat(rows+[ev(a)],p).rank()for a in targets];records.append({'t':at,'prime':p,'source_rank':r,'augmented_ranks':rs});print('PL_MODULAR_DISCOVERY',at,r,rs,time.monotonic()-st,flush=True)
Path('work/5595_triple_cubic_PL_modular_probe.json').write_text(json.dumps({'status':'FINITE_FIELD_DISCOVERY_ONLY_NOT_CHAR0_MEMBERSHIP','records':records,'seconds':time.monotonic()-st},indent=2)+'\n')
