import json
from pathlib import Path
p=json.load(open('work/2106_squared_cross_span_D1.json'));a=json.load(open('work/2111_squared_parameter_annihilator_D3.json'));w={'products':p['QQ_certificate'],'annihilator':a['QQ_witness']};Path('research_inputs/scalar_quarter_rankone_traceful_squared_exception_witness.json').write_text(json.dumps(w,indent=2)+'\n')
parent=Path('code/verify_scalar_quarter_rankone_traceful_squared_involution_excluded.py').read_text();prefix=parent[parent.index('import json'):parent.index('h=[1,-1')].replace('import json,math','import json,math,hashlib').replace("SLUG='scalar_quarter_rankone_traceful_squared_involution_excluded'","SLUG='scalar_quarter_rankone_traceful_squared_exception_reduction'")
prior=Path('code/verify_scalar_quarter_rankone_diagonal_complete.py').read_text();normal=prior[prior.index('def group(pp):'):prior.index('# Reuse the proved')]
script='''"""All D1 candidates reduce to the two conjugate exceptional parameter fibers."""\n'''+prefix+'''
from flint import fmpq_poly
from sympy.polys.rings import ring
from scalar_quarter_known_unit_polynomial_rows import primitive_with_unit_ratio
from exact_polynomial_span import verify_polynomial_span
u=s.Symbol('u',real=True);N=N.subs(t,u+1);R,*_=ring(list(s.symbols('v:12'))+[u],s.QQ);q=R.gens[-1]
'''+normal+'''
prior_path=ROOT/'certificates/scalar_quarter_rankone_traceful_squared_open_reduction_certificate.json';prior=json.loads(prior_path.read_text());assert prior['status']=='PASS'
# The prior theorem proves v5=v8=0 and v1!=0 on the whole D1 domain.
for j in [5,8]:N[:,j]=s.zeros(66,1)
D=native_pfaffians(N,(u,),());g=D['context'].gens();ee=[-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1];ve=[ee[PAIRS[j][0]]*ee[PAIRS[j][1]] for j in free];pe=s.prod(ee[:6]);assert ve==[1,-1,1,-1,-1,1,-1,1,1,-1,-1,1]
for row,(i,j) in enumerate(PAIRS):
 for col in range(12):
  if N[row,col]:assert ee[i]*ee[j]==ve[col]
def sources_for(desired,excluded,degree):
 raw=[]
 for ix,pp in D['sources']:
  if not pp:continue
  char=s.prod(ee[j] for j in ix)
  for j in range(12):
   if j not in excluded and char*ve[j] in desired:raw.append(normalize(pp*g[j]))
 return [pp*q**e for e in range(degree+1) for pp in raw]
witness_path=ROOT/'research_inputs/scalar_quarter_rankone_traceful_squared_exception_witness.json';witness=json.loads(witness_path.read_text());sources=sources_for({1},[5,8],1);labels=[[11,1,1],[11,4,0],[11,10,1]];targets=[normalize(D['SS']*g[j]*g[k])*(q+2)**e for j,k,e in labels];verify_polynomial_span(sources,targets,witness['products']);print('SQUARED_THREE_GLOBAL_CROSS_IDENTITIES_QQ_PASS',flush=True)
# P and v1 are units, so the first product implies v11=0.
N[:,11]=s.zeros(66,1);D=native_pfaffians(N,(u,),());g=D['context'].gens();sources=sources_for({pe},[5,8,11],3);annihilator=q*q+8*q+8;target=normalize(D['SS']*g[1]**2)*annihilator;verify_polynomial_span(sources,[target],witness['annihilator']);print('SQUARED_GLOBAL_PARAMETER_ANNIHILATOR_QQ_PASS',flush=True)
report={'status':'PASS','scope':'Entire D1 projection type U0minus+<c²+t*d²+a²>, t!=0,+/-1, no natural symmetry hypothesis.',
 'conclusion':'Every rank-six candidate has v1!=0,v5=v8=v11=0 and t²+6t+1=0. Normalize v1=1. Only the two conjugate exceptional fibers remain; this certificate alone does not exclude those fibers.',
 'full_uniform_kernel_dimension':12,'compact_free_rows':free,'compact_basis_minor':'16384/t³','known_parameter_units':'u,u+1,u+2, with u=t-1; D1 domain t!=0,+/-1',
 'product_labels':labels,'annihilator_in_u':'u²+8u+8','original_QQ_annihilator_source_count':len(sources),'witness':str(witness_path.relative_to(ROOT)),'witness_sha256':hashlib.sha256(witness_path.read_bytes()).hexdigest(),'prior_open_certificate':str(prior_path.relative_to(ROOT)),
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Exceptional fibers and whole AS classification remain to be excluded/classified independently.','Otherpencils/rankdrops/onepoint/fatdouble/empty/globalclassification/auditsremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print('PASS WHOLE D1 REDUCED TO TWO CONJUGATE EXCEPTIONAL FIBERS',flush=True)
'''
Path('code/verify_scalar_quarter_rankone_traceful_squared_exception_reduction.py').write_text(script)
