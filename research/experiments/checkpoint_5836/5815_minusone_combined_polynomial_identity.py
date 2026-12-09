from pathlib import Path
import json,gzip,sys,time,itertools
from flint import fmpq,fmpq_poly
sys.path.insert(0,'code');sys.path.insert(0,'work');from importlib import import_module
st=time.monotonic();m=import_module('5793_fixed_xy_original_model').build_fixed_xy_original_model('.',-1,-1);point=json.load(gzip.open('work/5796_minusone_tau9_linear_witness.json.gz','rt'));cols=point['selected_source_columns'];q=sum((p for j,p in enumerate(m['normalized_sources'])if j not in cols),m['tc'].constant(0));d=json.load(open('work/5743_minusone_numerator_proposal.json'));D=fmpq_poly([fmpq(c)for c in d['D_coefficients']]);N=[]
for rec in d['chunks']:
 chunk=json.load(gzip.open(rec['path'],'rt'));assert chunk['start']==len(N);N.extend([[fmpq_poly([fmpq(c)for c in cs])for cs in row]for row in chunk['numerators']])
assert len(N)==1128 and all(len(row)==6 for row in N);mons=sorted({tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)});where={ex:i for i,ex in enumerate(mons)};zero=fmpq_poly([])
def vector(p):
 dd={}
 for ex,c in p.to_dict().items():dd.setdefault(where[ex[:12]],{})[ex[12]]=c
 return {i:fmpq_poly([v.get(j,0)for j in range(max(v)+1)])for i,v in dd.items()}
rhs=[[zero for j in range(6)]for i in range(1365)];L=json.load(open('work/5799_minusone_five_linear_RR.json'))['linear_forms'];NL=[]
for row in L:
 rr=[]
 for v in row:
  n,den=fmpq_poly([fmpq(c)for c in v['n']]),fmpq_poly([fmpq(c)for c in v['d']]);assert not D%den;rr.append(n*(D//den))
 NL.append(rr)
for k in range(12):
 for i,p in vector(m['normalized_P']*m['tc'].gen(k)).items():
  for j in range(5):rhs[i][j]+=p*NL[j][k]
for i,p in vector(q).items():rhs[i][5]=D*p
for a,k in enumerate(cols):
 for i,p in vector(m['normalized_sources'][k]).items():
  for j,n in enumerate(N[a]):
   if n:rhs[i][j]-=p*n
 if a%200==0:print('MINUSONE_FULL_POLYNOMIAL_COEFFICIENT_REPLAY',a,1128,time.monotonic()-st,flush=True)
assert all(not p for row in rhs for p in row);_,fac=D.factor();out={'status':'PASS_MINUSONE_GENERIC_FIVE_PL_AND_ONE_EXTRA_SOURCE_IDENTITIES_ALL1365_POLYNOMIAL_ROWS','all1365_original_rows':True,'targets':6,'selected_sources':1128,'common_D_degree':D.degree(),'max_numerator_degree':d['max_numerator_degree'],'denominator_factors':[{'coefficients':list(map(str,p.coeffs())),'degree':p.degree(),'multiplicity':int(e)}for p,e in fac],'finite_point_agreement_used_as_proof':False,'seconds':time.monotonic()-st};Path('work/5815_minusone_combined_polynomial_identity.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'factor_degrees',[(p.degree(),e)for p,e in fac],'seconds',out['seconds'],flush=True)
