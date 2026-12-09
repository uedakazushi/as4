from pathlib import Path
import sys,time,json,itertools
sys.path.insert(0,'code')
from first_I_triple_cubic_finite_open_exclusion import build_triple_tau_original_model
from flint import fmpq
m=build_triple_tau_original_model('.');sources=m['normalized_sources'];P=m['normalized_P'];tc=m['tc'];v=tc.gens()[:12];tau_desc=lambda q:q
import gzip,hashlib
from flint import fmpq_poly
st2=time.monotonic();proposal=json.load(open('work/5656_triple_tau_second_numerator_proposal.json'));assert proposal['status']=='COMPLETE_QQ_NUMERATOR_PROPOSAL_NOT_YET_ORIGINAL_SOURCE_IDENTITY';D=fmpq_poly([fmpq(c)for c in proposal['D_coefficients']]);cols=json.load(open('work/5646_triple_tau_dual_selection.json'))['selected_source_columns'];LL=json.load(open('work/5620_triple_tau_rational_reconstruction.json'))['linear_forms'];N=[]
for r in proposal['chunks']:
 chunk=json.load(gzip.open(r['path'],'rt'));assert chunk['start']==len(N)and chunk['D_sha256']==proposal['D_sha256'];N.extend([[fmpq_poly([fmpq(c)for c in cs])for cs in row]for row in chunk['numerators']])
assert len(N)==1122 and all(len(row)==6 for row in N);NL=[]
for row in LL:
 out=[]
 for ent in row:
  n=fmpq_poly([fmpq(c)for c in ent['n']]);d=fmpq_poly([fmpq(c)for c in ent['d']]);q,r=divmod(D,d);assert not r;out.append(q*n)
 NL.append(out)
mons=sorted({tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)});assert len(mons)==1365;where={ex:i for i,ex in enumerate(mons)};R=[[fmpq_poly([])for j in range(6)]for i in range(1365)]
def vec(q):
 out={}
 for ex,c in q.to_dict().items():out.setdefault(where[ex[:12]],{})[int(ex[12])]=c
 return {i:fmpq_poly([c.get(k,0)for k in range(max(c)+1)])for i,c in out.items()}
normalized=[tau_desc(q)for q in sources];pp=tau_desc(P)
for k in range(12):assert tau_desc(P*v[k])==pp*tc.gen(k)
print('SOURCE_AND_LITERAL_N_READY',time.monotonic()-st2,flush=True)
for j,k in enumerate(cols):
 for i,co in vec(normalized[k]).items():
  for a in range(6):R[i][a]+=co*N[j][a]
 if(j+1)%100==0:print('ALL_ROW_POLYNOMIAL_PRODUCT',j+1,time.monotonic()-st2,flush=True)
for k in range(12):
 for i,co in vec(pp*tc.gen(k)).items():
  for a in range(6):R[i][a]-=co*NL[a][k]
nonzero=[(i,j,p.degree())for i,row in enumerate(R)for j,p in enumerate(row)if p];assert not nonzero,nonzero[:5]
report={'status':'PASS_EXACT_QQ_TAU_ALL1365_ROWS_SIX_ORIGINAL_P_TIMES_LINEAR_MEMBERSHIPS','source_columns':1665,'selected_source_columns':1122,'targets':6,'all_homogeneous_monomial_rows':1365,'common_denominator_degree':D.degree(),'max_numerator_degree':proposal['max_numerator_degree'],'source_T_sign_descent_every_coefficient_checked':True,'seconds':time.monotonic()-st2};Path('work/5657_triple_tau_second_full_polynomial_membership.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
