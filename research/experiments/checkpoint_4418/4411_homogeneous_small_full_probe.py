from pathlib import Path
import sys,json,itertools,functools,time
sys.path.insert(0,'code')
from formI_mu3_curve_QQ_sources import fresh_mu3_curve_sources
from flint import fmpq,nmod_mpoly_ctx,nmod_mat
st=time.monotonic();inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_all_closed_linear_necessity.json'));data=fresh_mu3_curve_sources(Path.cwd(),inp);p=1009;at=2;ctx=nmod_mpoly_ctx.get(('u0','bb','u4','u5','u6','u7','u8'),p);u0,bb,u4,u5,u6,u7,u8=ctx.gens();one=ctx.constant(1);zero=ctx.constant(0);A=((3*at-14)*bb-(128*at+8)*u5-(14*at+4)*u6+2*u8)*pow(34,-1,p);U=[u0,12*A+5*bb,7*A+3*bb,-at*A-18*at*u5-2*at*u6,u4,u5,u6,u7,u8]
def terms(ts):
 out=zero
 for m,e,c in ts:
  cc=fmpq(c);v=ctx.constant(int(cc.numerator)*pow(int(cc.denominator),-1,p)*pow(at,int(e),p)%p)
  for j,k in enumerate(m):
   if k:v*=U[j]**int(k)
  out+=v
 return out
C=[[zero]*12 for _ in range(12)]
for key,ts in data['C_coefficients'].items():
 i,j=map(int,key.split(','));C[i][j]=terms(ts);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
P=pf(tuple(range(6)));Q=[terms(r['terms'])for r in data['quadric_coefficients']];F=[pf(ix)for ix in itertools.combinations(range(12),8)];variables=ctx.gens();out=[]
def mons(d):
 return [functools.reduce(lambda a,j:a*variables[j],ix,one)for ix in itertools.combinations_with_replacement(range(7),d)]
for degree in [2,3,4,5]:
 polys=[z*m for z in Q for m in mons(degree-2)]+([]if degree<4 else[z*m for z in F for m in mons(degree-4)]);ds=[v.to_dict()for v in polys];rows=sorted({m for d in ds for m in d});M=nmod_mat([[int(d.get(m,0))for d in ds]for m in rows],p);rank=M.rank();r={'degree':degree,'rows':len(rows),'source_columns':len(polys),'rank':rank,'quotient_Hilbert':len(rows)-rank,'seconds':time.monotonic()-st};out.append(r);print(r,flush=True)
Path('work/4411_homogeneous_small_full_probe.json').write_text(json.dumps({'status':'GF_DISCOVERY_ONLY','prime':p,'q':at,'records':out},indent=2)+'\n')
