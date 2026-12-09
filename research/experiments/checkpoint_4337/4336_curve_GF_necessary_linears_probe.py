from pathlib import Path
import sys,json,itertools,functools,time
sys.path.insert(0,'code')
from formI_mu3_curve_QQ_sources import fresh_mu3_curve_sources
from flint import fmpq,nmod_mpoly_ctx,nmod_mat
start=time.monotonic();root=Path.cwd();inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_q_minus25_complete.json'));source=fresh_mu3_curve_sources(root,inp);p=1009;point=2;out=[]
for boundary in [False,True]:
 nv=8 if boundary else 9;ctx=nmod_mpoly_ctx.get(tuple('u'+str(i)for i in range(nv)),p);u=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1)
 def terms(data):
  dd={}
  for m,e,c in data:
   if boundary and m[8]:continue
   co=fmpq(c);v=int(co.numerator)*pow(int(co.denominator),-1,p)*pow(point,int(e),p)%p;mm=tuple(m[:nv]);dd[mm]=(dd.get(mm,0)+v)%p
  return ctx.from_dict(dd)
 C=[[zero]*12 for _ in range(12)]
 for key,data in source['C_coefficients'].items():
  i,j=map(int,key.split(','));C[i][j]=terms(data);C[j][i]=-C[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return one
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 P=pf(tuple(range(6)));Q=[terms(r['terms'])for r in source['quadric_coefficients']];records=[]
 for degree in [3,4]:
  cols=[q*v for q in Q for v in u]if degree==3 else[q*u[i]*u[j]for q in Q for i,j in itertools.combinations_with_replacement(range(nv),2)]+[pf(ix)for ix in itertools.combinations(range(12),8)]
  targets=[P]if degree==3 else[P*v for v in u];dd=[v.to_dict()for v in cols+targets];mons=sorted({m for d in dd for m in d});M=nmod_mat([[int(d.get(m,0))for d in dd]for m in mons],p);R,rk=M.rref();pivs=[next(j for j in range(M.ncols())if R[i,j])for i in range(rk)];targetpivs=[(i,j-len(cols))for i,j in enumerate(pivs)if j>=len(cols)];rels=[]
  for j in range(len(targets)):
   if any(k==j for i,k in targetpivs):continue
   co=[0]*len(targets);co[j]=1
   for i,k in targetpivs:co[k]=(-int(R[i,len(cols)+j]))%p
   rels.append(co)
  rec={'degree':degree,'rows':len(mons),'sources':len(cols),'source_rank':rk-len(targetpivs),'augmented_rank':rk,'necessary_linear_relation_coefficients_GF':rels};records.append(rec);print(boundary,rec,time.monotonic()-start,flush=True)
 out.append({'boundary_u8_zero':boundary,'prime':p,'q':point,'degrees':records})
Path('work/4336_curve_GF_necessary_linears_probe.json').write_text(json.dumps({'status':'GF_DISCOVERY_ONLY','records':out},indent=2)+'\n')
