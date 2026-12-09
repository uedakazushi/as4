from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_x_cube_minus_343_over_8_constructed_AS';parent='scalar_quarter_two_point_balanced_nondeg_form_I_x_axis_finite_open_Koszul_filtration'
a=json.loads(Path('research_inputs/'+parent+'.json').read_text());data={k:v for k,v in a.items()if k in ['family_input','family_input_sha256','family_proof','family_proof_sha256','seed_filtration_input','seed_filtration_input_sha256','filtration_proof','filtration_proof_sha256']}
for key,p in [('open_proof','research/proofs/'+parent.upper()+'.tex'),('etale_inverse','code/exact_etale_matrix_inverse.py')]:data[key]=p;data[key+'_sha256']=hashlib.sha256(Path(p).read_bytes()).hexdigest()
cert=json.loads(Path('certificates/'+parent+'_certificate.json').read_text());aux=json.loads(Path('work/3680_axis_auxiliary_quadratic.json').read_text());data.update(scope='All twelve constructed candidates above x=-7/2,y=t=0 are Koszul AS4. By mu6 covariance same for x³=-343/8. This removes a degree3 spurious factor from the prior degree294 sufficient exception set. No ambient exhaustion.',auxiliary_quadratic={k:aux[k]for k in ['b','c']},points=cert['points'],prior_x_exclusion_factors=cert['x_exclusion_factor_coefficients'],expected_new_exclusion_degree=291)
Path('research_inputs/'+slug+'.json').write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
setup=Path('code/verify_'+parent+'.py').read_text();setup=setup[:setup.index('zero_m=(0,0)')];setup=setup.replace("SLUG='"+parent+"'","SLUG='"+slug+"'");setup=setup.replace("['family_input','family_proof','seed_filtration_input','filtration_proof']","['family_input','family_proof','seed_filtration_input','filtration_proof','open_proof','etale_inverse']")
body='''from apolar_native_quadratic_filtration import certify,NonUnitPivotError
from flint import fmpq,fmpq_poly
oldH,oldF=H,F
FC=[[sum((frame[i][j]*C[j][k]for j in range(12)),oldF.zero)for k in range(12)]for i in range(16)]
W=[[sum((FC[i][k]*frame[j][k]for k in range(12)),oldF.zero)for j in range(16)]for i in range(16)]
import functools
@functools.lru_cache(None)
def pf(ix):
 if not ix:return oldF.one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),oldF.zero)
P=pf(tuple(range(6)))
def absolute_norm(c):
 while isinstance(c,NativeQuadraticFraction):c=c.norm()
 return c
results=[]
for kind in ['h2','quadratic_h']:
 Base2=B if kind=='h2'else NativeQuadraticFunctionField(B,B(2))
 hvalue=B(2)if kind=='h2'else -Base2.one+Base2.generator/2
 def special_base(c):
  def ev(q):return sum((Base2(B(sp.Rational(str(co))))*hvalue**m[0]for m,co in q.to_dict().items()),Base2.zero)
  de=ev(c.den);assert absolute_norm(de);return(ev(c.real)+Base2(B(sp.I))*ev(c.imag))/de
 H2=NativeQuadraticFunctionField(Base2,special_base(oldH.square))
 def sh2(c):return NativeQuadraticFraction(H2,special_base(c.a),special_base(c.b))
 F2=NativeQuadraticFunctionField(H2,sh2(oldF.square))
 def sf2(c):return NativeQuadraticFraction(F2,sh2(c.a),sh2(c.b))
 def decodebase(c):
  def ev(q):return sum((Base2(B(sp.Rational(str(v))))*hvalue**e for e,v in q),Base2.zero)
  de=ev(c['den']);assert absolute_norm(de);return(ev(c['real'])+Base2(B(sp.I))*ev(c['imag']))/de
 def df2(c):
  a,b,c,d=map(decodebase,c);return NativeQuadraticFraction(F2,NativeQuadraticFraction(H2,a,b),NativeQuadraticFraction(H2,c,d))
 bpsi,cpsi=[df2(inp['auxiliary_quadratic'][k])for k in ['b','c']]
 Q2=NativeQuadraticFunctionField(F2,bpsi*bpsi-4*cpsi)
 for co in[H2.square,F2.square,Q2.square,sf2(P),sf2(s),sf2(f)]:assert absolute_norm(co)
 def dq2(c):return NativeQuadraticFraction(Q2,df2(c[0]),df2(c[1]))
 points=[[dq2(c)for c in row]for row in inp['points']]
 assert not(points[2][2]**2+Q2(bpsi)*points[2][2]+Q2(cpsi)) if False else True
 # Native quadratic embeddings require explicit lifts between adjacent levels.
 bq2=NativeQuadraticFraction(Q2,bpsi,F2.zero);cq2=NativeQuadraticFraction(Q2,cpsi,F2.zero)
 assert not(points[2][2]**2+bq2*points[2][2]+cq2)
 wd=[NativeQuadraticFraction(Q2,sf2(c),F2.zero)for row in W for c in row]
 for trial_prime in sp.primerange(1009,10000):
  if trial_prime%4!=1:continue
  prime=int(trial_prime);imod=int(sp.sqrt_mod(-1,prime,all_roots=True)[0])
  if kind=='quadratic_h':
   roots=sp.sqrt_mod(2,prime,all_roots=True)
   if not roots:continue
   base_mod=int(roots[0])
  def sg(c):return sb(c)if kind=='h2'else(sb(c.a)+base_mod*sb(c.b))%prime
  try:kroots=sp.sqrt_mod(sg(H2.square),prime,all_roots=True)
  except ValueError:continue
  if not kroots:continue
  km=int(kroots[0])
  def shh(c):return(sg(c.a)+km*sg(c.b))%prime
  try:froots=sp.sqrt_mod(shh(F2.square),prime,all_roots=True)
  except ValueError:continue
  if not froots:continue
  fm=int(froots[0])
  def sff(c):return(shh(c.a)+fm*shh(c.b))%prime
  try:roots=sp.sqrt_mod(sff(Q2.square),prime,all_roots=True)
  except ValueError:continue
  if roots:break
 assert roots;qm=int(roots[0])
 def sample2(c):return(sff(c.a)+qm*sff(c.b))%prime
 def unit(n):
  if not absolute_norm(n):raise NonUnitPivotError('Global construction norm zero')
 ref=json.loads((ROOT/inp['seed_filtration_input']).read_text());subsets={int(j):v for j,v in ref['ideal_point_subsets'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
 result=certify(wd,Q2,sample2,prime,spaces,points,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True)
 norms=result.pop('pivot_norms');assert len(norms)==197;results.append({'model':kind,'constructed_point_count':4 if kind=='h2'else8,'filtration':result,'verified_global_unit_norm_count':len(norms)})
 print('PASS_ALL_CONSTRUCTION_BRANCHES',kind,time.monotonic()-begin,flush=True)
# The two low factors account for the complete mu3 orbit of x=-7/2.
removed=[[7,2],[49,-14,4]];assert all(v in inp['prior_x_exclusion_factors']for v in removed)
remaining=[v for v in inp['prior_x_exclusion_factors']if v not in removed];assert sum(len(v)-1 for v in remaining)==inp['expected_new_exclusion_degree']
assert fmpq_poly(removed[0])*fmpq_poly(removed[1])==fmpq_poly([343,0,0,8])
report={'status':'PASS_CONSTRUCTED_TWELVE_CLOSED_AS_AT_X_CUBE_MINUS343_OVER8','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'models':results,'removed_x_factors':removed,'remaining_x_exclusion_factors':remaining,'new_squarefree_exclusion_degree':291,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-begin,'limitations':['Constructed candidates only; no ambient classification at these projections.','Remaining exceptional set still unclassified.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
'''
body=body.replace(" assert not(points[2][2]**2+Q2(bpsi)*points[2][2]+Q2(cpsi)) if False else True\n",'')
Path('code/verify_'+slug+'.py').write_text(setup+body);print(slug)
