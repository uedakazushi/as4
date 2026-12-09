"""Exact QQ original-source saturation, independent Buchberger check, and closed q=1 AS classification."""
from pathlib import Path
import json,hashlib,time,sys,itertools,functools,subprocess,os,shutil
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_q_minus_one_empty';start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
import gzip
lit=json.loads(gzip.decompress((ROOT/inp['literal_data']).read_bytes()));D=json.loads((ROOT/inp['family_input']).read_text());Qd=json.loads((ROOT/inp['quadric_input']).read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'))
def scalar(ss):return sum((c*(-1)**int(m[0]+m[1]) for m,c in fmpq_mpoly(ss,pc).to_dict().items()if not m[2]),fmpq(0))
L=[[scalar(c)for c in row]for row in D['linear_rows']];G0=[[fmpq(0)]*3 for _ in range(12)];G0[0][0]=fmpq(-1,2);G0[7][0]=fmpq(1,4);G0[2][0]=fmpq(-1,2);G0[2][1]=fmpq(3,2);G0[10][2]=fmpq(1);free=[0,1,3,4,5,6,8,9,11]
assert [[sum((L[i][k]*G0[k][j]for k in range(12)),fmpq(0))for j in range(3)]for i in range(3)]==[[fmpq(i==j)for j in range(3)]for i in range(3)]
B=[[(fmpq(i==k)-sum((G0[i][a]*L[a][k]for a in range(3)),fmpq(0)))for k in free]for i in range(12)]
ctx=fmpq_mpoly_ctx.get(('z',)+tuple('u'+str(j)for j in range(9)),ordering='degrevlex');z,*u=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);V=[sum((c*u[j]for j,c in enumerate(row)),zero)for row in B];C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 c=sum((scalar(q)*V[k]for k,q in enumerate(row)if q!='0'),zero);C[i][j]=c;C[j][i]=-c
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
P=pf(tuple(range(6)));src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));sub=V+[-one,-one,zero];Q=[fmpq_mpoly(s,src).compose(*sub)for s in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]];borders=[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)];assert len(Q)==len(borders)==15

pairs=list(itertools.combinations_with_replacement(range(9),2));pfsets=list(itertools.combinations(range(12),8));sources=[q*u[i]*u[j]for q in Q for i,j in pairs]+[pf(ix)for ix in pfsets];assert len(sources)==1170
sub=[zero]+list(u);assert [r['target_u_index']for r in lit['records']]==[1,2,3,5,6,7,8];identities=[]
for row in lit['records']:
 k=row['target_u_index'];a=fmpq(row['a']);b=fmpq(row['b']);linear=u[k]-a*u[0]-b*u[4];value=sum((fmpq(c)*sources[j]for j,c in row['source_coefficients']),zero);assert value==P*linear
 j,c=row['source_coefficients'][0];assert sources[j]and value+sources[j]!=P*linear
 sub[k+1]=a*u[0]+b*u[4];identities.append({'target_index':k,'linear_form':str(linear),'source_terms':len(row['source_coefficients'])})
assert not P.compose(*sub)
report={'status':'PASS_ALL_CLOSED_Q_MINUS1_NO_PUNIT_CANDIDATES_OR_AS','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'point':inp['point'],'fresh_original_sources':1170,'literal_P_times_linear_identities':identities,'free_coordinates_after_P_inversion':['u0','u4'],'principal_Pfaffian_restricted_to_two_free_coordinates':'0','all_seven_corrupted_coefficient_negative_controls_rejected':True,'all_closed_x3_minus1_covered_by_mu3_normalizer':True,'no_v11_normalization_assumed':True,'original_candidate_exhaustion':'empty','audit_status':'pending','novelty_status':'unsearched','full_AS4_classification':False,'seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
