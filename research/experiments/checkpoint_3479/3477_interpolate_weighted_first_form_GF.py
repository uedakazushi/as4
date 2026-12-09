"""Weighted homogeneous interpolation of trace-family common numerators.

All outputs remain GF discoveries until full original QQ identities are checked.
"""
from pathlib import Path
import sys,json,gzip,time,hashlib
from flint import nmod_mat
st=time.monotonic();prime=int(sys.argv[1]);manifest_path=Path('work/3476_first_form_sampling_manifest.json');manifest=json.loads(manifest_path.read_text());points=manifest['points'];train=manifest['training_count'];folder=Path('work/3476_samples_'+str(prime));values=[]
for i,(a,b)in enumerate(points):
 d=json.loads(gzip.decompress((folder/('sample_'+str(i).zfill(4)+'.json.gz')).read_bytes()));assert d['prime']==prime and d['alpha']==a and d['beta']==b and d['pade_invalid_count']==0 and d['common_denominator_degree']==42;row=d['charpoly_polynomial_coefficients']+[c for r in d['trace_polynomial_coefficients']for c in r];assert len(row)==157;values.append(row)
vc=[0,5,2,1,3,4,1,0,5,2,4,3];weights=[(-k)%6 for k in range(13)]+[(vc[j]-4-k)%6 for j in range(12)for k in range(12)];powers=[([pow(a,j,prime)for j in range(49)],[pow(b,j,prime)for j in range(49)])for a,b in points];result=[[]for _ in range(157)];checked=0
for degree in range(49):
 for weight in range(6):
  ids=[i for i,w in enumerate(weights)if w==weight];monomials=[(degree-b-c,b,c)for b in range(degree+1)for c in range(degree-b+1)if(2*degree+2*b+c-weight)%6==0];n=len(monomials)
  if not n:
   assert all((values[i][k][degree]if degree<len(values[i][k])else 0)==0 for i in range(len(points))for k in ids),('FORBIDDEN_WEIGHT_DATA',degree,weight);continue
  assert n<=train;V=nmod_mat([[ap[b]*bp[c]%prime for a,b,c in monomials]for ap,bp in powers],prime);A=nmod_mat([[V[i,j]for j in range(n)]for i in range(n)],prime);B=nmod_mat([[(values[i][k][degree]if degree<len(values[i][k])else 0)for k in ids]for i in range(n)],prime)
  try:C=A.solve(B)
  except ZeroDivisionError:
   RR,rank=V.transpose().rref();assert rank==n;piv=[];j=0
   for i in range(rank):
    while not RR[i,j]:j+=1
    piv.append(j);j+=1
   A=nmod_mat([[V[i,j]for j in range(n)]for i in piv],prime);B=nmod_mat([[(values[i][k][degree]if degree<len(values[i][k])else 0)for k in ids]for i in piv],prime);C=A.solve(B)
  expected=nmod_mat([[(values[i][k][degree]if degree<len(values[i][k])else 0)for k in ids]for i in range(len(points))],prime);assert V*C==expected,('GLOBAL_WEIGHTED_INTERPOLATION_INVALID',degree,weight,n);checked+=len(points)*len(ids)
  for row,mon in enumerate(monomials):
   for col,k in enumerate(ids):
    co=int(C[row,col])
    if co:result[k].append([*mon,co])
 if degree%6==0:print('WEIGHTED_DEGREE_DONE',prime,degree,'terms',sum(map(len,result)),time.monotonic()-st,flush=True)
# The polynomial leading coefficient is the common denominator, normalized at 0.
assert all(sum(t[:3])<=42 for t in result[12]);assert next(t[3]for t in result[12]if t[:3]==[0,0,0])==1
def evaluate(polys,a,b):
 out=[]
 for terms in polys:
  co=[]
  for x,y,t,c in terms:
   d=x+y+t
   while len(co)<=d:co.append(0)
   co[d]=(co[d]+c*pow(a,y,prime)*pow(b,t,prime))%prime
  while co and not co[-1]:co.pop()
  out.append(co)
 return out
extra=[]
for a,b in [(2,3),(17,29)]:
 path=Path('work/3475_canonical_Newton_'+str(prime)+'_128_'+str(a)+'_'+str(b)+'.json.gz')
 if path.exists():
  d=json.loads(gzip.decompress(path.read_bytes()));expected=d['charpoly_polynomial_coefficients']+[c for r in d['trace_polynomial_coefficients']for c in r];assert evaluate(result,a,b)==expected;extra.append([a,b])
report={'status':'PASS_GF_WEIGHTED_GLOBAL_TRACE_MODEL_INTERPOLATION_NOT_QQ_OR_AS_PROOF','prime':prime,'manifest_sha256':hashlib.sha256(manifest_path.read_bytes()).hexdigest(),'training_directions':train,'validation_directions':len(points)-train,'coefficient_evaluation_checks':checked,'extra_direction_checks':extra,'parameter_weights':[2,4,3],'z_weight':1,'charpoly_coefficients':result[:13],'trace_coefficients':[result[13+12*j:13+12*(j+1)]for j in range(12)],'total_nonzero_terms':sum(map(len,result)),'terms_per_coefficient':list(map(len,result)),'seconds':time.monotonic()-st};Path('work/3477_weighted_model_'+str(prime)+'.json.gz').write_bytes(gzip.compress(json.dumps(report).encode()));print('GLOBAL_GF_MODEL_DONE',prime,report['total_nonzero_terms'],time.monotonic()-st,flush=True)
