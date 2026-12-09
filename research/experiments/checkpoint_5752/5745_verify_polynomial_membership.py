from pathlib import Path
import json,gzip,sys,time,itertools
from flint import fmpq,fmpq_poly
st=time.monotonic();kind=sys.argv[1];large=kind=='large';d=json.load(open('work/5743_'+kind+'_numerator_proposal.json'));D=fmpq_poly([fmpq(c)for c in d['D_coefficients']]);NY=[]
for rec in d['chunks']:
 ch=json.load(gzip.open(rec['path'],'rt'));assert ch['start']==len(NY);NY.extend([[fmpq_poly([fmpq(c)for c in col])for col in row]for row in ch['numerators']])
if large:
 sys.path.insert(0,'code');from first_I_double_cubic_point_exclusion import build_double_cubic_point_model
 m=build_double_cubic_point_model('.');src=m['normalized_sources'];targets=[m['normalized_P']*m['tc'].gen(i)for i in range(12)];point=json.load(gzip.open('work/5670_double_point_witnesses/tau9.json.gz','rt'));cols=point['selected_source_columns'];mons=sorted({tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)});assert len(mons)==1365;wh={ex:i for i,ex in enumerate(mons)};z=fmpq_poly([]);nc=5
 def vector(p):
  dd={}
  for ex,c in p.to_dict().items():dd.setdefault(wh[ex[:12]],{})[ex[12]]=c
  return {i:fmpq_poly([v.get(j,0)for j in range(max(v)+1)])for i,v in dd.items()}
 sv=[vector(src[k])for k in cols];tv=[vector(q)for q in targets];L=json.load(open('work/5722_double_tau_linear_RR.json'))['linear_forms'];NL=[]
 for row in L:
  NL.append([fmpq_poly([fmpq(c)for c in v['n']])*(D//fmpq_poly([fmpq(c)for c in v['d']]))for v in row])
 rhs=[[z for j in range(nc)]for i in mons]
 for j in range(nc):
  for k,v in enumerate(tv):
   for i,p in v.items():rhs[i][j]+=p*NL[j][k]
else:
 # Rebuild every restricted source and target from original data.
 ns={};exec(Path('work/5733_double_tau_small_membership_build.py').read_text(),ns);sv=[ns['sv'][k]for k in ns['cols']];tv=ns['bsel'];mons=ns['mons'];cols=ns['cols'];nc=4;z=fmpq_poly([]);rhs=[[v.get(i,z)*D for v in tv]for i in range(210)]
assert len(sv)==len(NY)
for k,(v,row)in enumerate(zip(sv,NY)):
 for i,p in v.items():
  for j,q in enumerate(row):
   if q:rhs[i][j]-=p*q
 if k%150==0:print('VERIFY_FULL_POLYNOMIAL_ROWS',kind,k,len(sv),time.monotonic()-st,flush=True)
assert all(not p for row in rhs for p in row)
report={'status':'PASS_EXACT_ORIGINAL_FULL_POLYNOMIAL_MEMBERSHIP_IDENTITY','kind':kind,'all_monomial_rows_verified':len(mons),'selected_source_columns':len(sv),'targets':nc,'common_denominator_degree':D.degree(),'max_numerator_degree':d['max_numerator_degree'],'finite_point_agreement_used_as_proof':False,'all_coefficients_exact_QQ':True,'seconds':time.monotonic()-st};Path('work/5745_'+kind+'_full_polynomial_membership.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
