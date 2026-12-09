from pathlib import Path
import sys,json,itertools,functools,time
sys.path.insert(0,'code')
from formI_mu3_curve_QQ_sources import fresh_mu3_curve_sources
from flint import fmpq,nmod_mpoly_ctx,nmod_mat
st=time.monotonic();inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_generic_complete.json'));data=fresh_mu3_curve_sources(Path.cwd(),inp);p=1009;at=2;ctx=nmod_mpoly_ctx.get(('u0','bb','u4','u5','u6','u7'),p);u0,bb,u4,u5,u6,u7=ctx.gens();one=ctx.constant(1);zero=ctx.constant(0);A=((3*at-14)*bb-(128*at+8)*u5-(14*at+4)*u6)*pow(34,-1,p);U=[u0,12*A+5*bb,7*A+3*bb,-at*A-18*at*u5-2*at*u6,u4,u5,u6,u7,zero]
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
P=pf(tuple(range(6)));Q=[terms(r['terms'])for r in data['quadric_coefficients']];variables=ctx.gens();out=[]
for degree in [3,4]:
 polys=[q*v for q in Q for v in variables]if degree==3 else[q*variables[i]*variables[j]for q in Q for i,j in itertools.combinations_with_replacement(range(6),2)]+[pf(ix)for ix in itertools.combinations(range(12),8)];targets=[P]if degree==3 else[P*v for v in variables];ds=[q.to_dict()for q in polys+targets];mons=sorted({m for d in ds for m in d});source=nmod_mat([[int(d.get(m,0))for d in ds[:len(polys)]]for m in mons],p);allmat=nmod_mat([[int(d.get(m,0))for d in ds]for m in mons],p);rec={'degree':degree,'monomial_rows':len(mons),'source_columns':len(polys),'source_rank':source.rank(),'augmented_rank':allmat.rank()};out.append(rec);print(rec,flush=True)
Path('work/4390_small_boundary_after_two_L.json').write_text(json.dumps({'status':'GF_DISCOVERY_ONLY_CONDITIONAL_ON_TWO_L','prime':p,'q':at,'records':out,'seconds':time.monotonic()-st},indent=2)+'\n')
