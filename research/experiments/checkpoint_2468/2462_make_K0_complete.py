from pathlib import Path
import json,gzip,hashlib
ip='scalar_quarter_two_point_balanced_nondeg_binary_witness_pole_data.json.gz';literal={'scope':'ClosedK0=0exactcandidatecoefficients/originalADwitnesses/exactfiniteKoszulpoints. Discoverybylimitsnotproofpremise; canonicalverifierchecksalloriginalidentities.','AD_QQ_regular_basis_order':'1,kappa,kappa²,kappa³,[r,r*kappa,r*kappa²,r*kappa³];kappa=sqrt209+i sqrt86','limits':json.loads(Path('work/2457_binary_K0_removable_F_limits.json').read_text()),'AD':json.loads(gzip.decompress(Path('work/2458_binary_K0_exact_AD_necessities.json.gz').read_bytes())),'flags':json.loads(gzip.decompress(Path('work/2461_binary_K0_exact_flags.json.gz').read_bytes())),'original_kernel_input_sha256':hashlib.sha256(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_bytes()).hexdigest()};assert literal['AD']['status']=='PASS'and literal['flags']['status']=='PASS';Path('research_inputs/'+ip).write_bytes(gzip.compress(json.dumps(literal,separators=(',',':')).encode(),9,mtime=0))
source=Path('work/2458_binary_K0_exact_AD_necessities.py').read_text();imports=source[:source.index('start=time.monotonic();')];body=source[source.index('K=s.QQ.algebraic_field'):source.index(' P=pf(tuple(range(6)));dim=')];body=body.replace("Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json')","(ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json')").replace("json.loads(Path('work/2457_binary_K0_removable_F_limits.json').read_text())","literal['limits']")
body+=r'''
 P=pf(tuple(range(6)));dim=8 if quad else 4;basis=[E(theta**j)for j in range(4)]+([rr*E(theta**j)for j in range(4)]if quad else[]);saved=next(c for c in literal['AD']['cases']if c['eta_sign']==sign);verified=0
 for char,block,free,ratios in [(0,[0,4,7],11,Fs),(1,[3,5,6],10,{j:Gs[j]/Gs[10]for j in [3,5,6]})]:
  witness=next(c for c in saved['blocks']if c['character']==char);assert witness['coordinate_indices']==block and witness['free_coordinate']==free
  indices=[ix for ix in itertools.combinations(range(12),8)if sum(fw[j]for j in ix)%3==char];assert indices==list(map(tuple,witness['source_indices']));sources=[pf(ix)for ix in indices]
  for h,j in enumerate(block):
   target=mul(P,add(values[j],scale(values[free],-ratios[j])));answer={}
   for index,co in witness['witnesses_QQ_regular_basis_coefficients'][h]:
    assert len(co)==dim;c=sum((E(K.convert(s.Rational(a)))*b for a,b in zip(co,basis)),E.zero);answer=add(answer,scale(sources[index],c))
   assert answer==target,('AllOriginalK0ADPolynomialCoefficients',sign,j);verified+=1
 print('PASS K0_ORIGINAL_SIX_AD_WITNESS_IDENTITIES',sign,flush=True);records.append({'eta_sign':sign,'original_AD_identities':verified,'field_degree':dim})
return records
'''
helper=imports+'\ndef verify_AD(ROOT,literal):\n start=time.monotonic()\n'+''.join(' '+line+'\n'if line else'\n'for line in body.splitlines())
source=Path('work/2459_binary_K0_exact_candidate_cover.py').read_text();body=source[source.index('K=s.QQ.algebraic_field'):];body=body.replace("json.loads(Path('work/2457_binary_K0_removable_F_limits.json').read_text())","literal['limits']")
i=body.index("Path('work/2459_binary_K0_exact_candidate_cover.json')");end=body.index(";print('PASS K0_EXACT_SIX_TOPS_PER_ETA",i);body=body[:i]+body[end+1:];body+='\nreturn results\n';helper+='\ndef verify_cover(ns,ROOT,literal):\n start=time.monotonic()\n'+''.join(' '+line+'\n'if line else'\n'for line in body.splitlines());Path('code/scalar_quarter_binary_K0_exact_necessities.py').write_text(helper)
source=Path('work/2461_binary_K0_exact_flags.py').read_text();header=source[:source.index('def series_class(E):')];header=header.replace("start=time.monotonic();ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py'", "ROOT=Path(__file__).resolve().parents[1]\nstart=time.monotonic();ns=runpy.run_path(str(ROOT/'code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py')")
header=header.replace("json.loads(Path('work/2457_binary_K0_removable_F_limits.json').read_text())","literal['limits']");pos=header.index("pd=json.loads");header=header[:pos]+"literal_path=ROOT/'research_inputs/"+ip+"';literal=json.loads(gzip.decompress(literal_path.read_bytes()))\nfrom scalar_quarter_binary_K0_exact_necessities import verify_AD,verify_cover\nnecessary_report={'AD':verify_AD(ROOT,literal),'cover':verify_cover(ns,ROOT,literal)}\n"+header[pos:];header=header.replace("Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz')","(ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz')")
body=source[source.index('results=[]'):];i=body.index(' KL=series_class(E);');end=body.index(' relations=[[wq',i);replacement=r'''
 saved=next(c for c in literal['flags']['cases']if c['eta_sign']==sign)
 def kconst(co):return sum((K.convert(s.Rational(c))*kappa**(len(co)-1-j)for j,c in enumerate(co)),K.zero)
 kappa=K.from_sympy(K.ext.as_expr())
 def econ(co):return NativeQuadraticFraction(E,kconst(co[0]),kconst(co[1]))if quad else kconst(co[0])
 D0=econ(saved['D0']);assert D0 and(not quad or D0.norm());Q=NativeQuadraticFunctionField(E,D0)
 def liftQ(co):return NativeQuadraticFraction(Q,co,E.zero)
 points=[[NativeQuadraticFraction(Q,econ(co[0]),econ(co[1]))for co in row]for row in saved['points']];wq=list(map(liftQ,wd));assert wd==list(map(econ,saved['wd']))
 assert points[:2]==[[Q.zero,Q.one,liftQ(ff*E((-tt+delta)/2)),Q.zero],[Q.zero,Q.one,liftQ(ff*E((-tt-delta)/2)),Q.zero]]
 prime,im,m86,m114,m209,kk,rm,tm=saved['embedding'];assert s.isprime(prime)and im*im%prime==prime-1 and m86*m86%prime==86 and m114*m114%prime==114 and m209*m209%prime==209
 def sampleK(co):
  out=0
  for a in co.to_list():out=(out*kk+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
  return out
 def sampleE(co):return(sampleK(co.a)+rm*sampleK(co.b))%prime if quad else sampleK(co)
 assert not quad or rm*rm%prime==sampleK(S)
 assert tm*tm%prime==sampleE(D0)
 def sample(co):return(sampleE(co.a)+tm*sampleE(co.b))%prime
''';body=body[:i]+replacement+body[end:]
i=body.index(' saved.update(status=');body=body[:i]+r'''
 results.append({'eta_sign':sign,'status':'PASS','r_quadratic':quad,'original_point_edges':4,'verified_nonzero_pivot_norms':197,'filtration':fil,'original_GL_coefficients':256,'AS_basefield_degree':16,'embedding_for_pivots_only':saved['embedding']});print('PASS K0_EXACT_FINITE_KOSZUL_FLAG',sign,'SECONDS',time.monotonic()-start,flush=True)
import hashlib
SLUG='scalar_quarter_two_point_balanced_nondeg_binary_witness_pole_complete'
necessary_path=ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_binary_necessity_certificate.json';necessary=json.loads(necessary_path.read_text());assert necessary['status']=='PASS'
necessary_input=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_necessity.json.gz';assert hashlib.sha256(necessary_input.read_bytes()).hexdigest()==necessary['input_sha256']
assert len(results)==2 and len(necessary_report['cover'])==2
report={'status':'PASS','scope':'ENTIRE closed K0=625T²−3074T+7921=0 binary projection fibers: exactly12 normalized rank6 P-unit scalar-cyclic tops per fixedt, ALL AS4/HS4, TWO full classes per Nakayama sign, full gradedAutGm. Original v11-gauge pole resolved by fullJ. Not global classification.','T_values':'(1537±12i√17974)/625','Y_values':'±(-85707±1068i√17974)/15625 with inner sign matching T','normalized_closed_candidates_per_fixed_t':12,'AS_classes_per_fixed_t_and_sign':2,'full_graded_Aut':'Gm','original_necessities_and_cover':necessary_report,'finite_flags':results,'input_sha256':hashlib.sha256(literal_path.read_bytes()).hexdigest(),'AS_recognition':'Actual scalar-cyclic apolar finite Koszul filtration => E quadratic=A! => original AS4/HS4. No finiteHshortcut.','gauge_pole':'One r root has v11zero; full original J takes it bijectively to the verified good-gauge root, so no candidate omitted.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','input_dependencies':{name:hashlib.sha256((ROOT/'research_inputs'/name).read_bytes()).hexdigest()for name in ['scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json','scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz','scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz']},'limitations':['Remaining closed A=0 fibers, highdegreepivotnormfactors/generalcorrections and globalcoverage/audits remain open.','Only graded automorphism groups.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE_CLOSED_K0_BINARY_TWELVE_AS_TWO_CLASSES',time.monotonic()-start,flush=True)
''';src=header+body;src=src.replace('Exact K0 Koszul flags from actual original tensors and independently verified finite points.','Entire closed K0 binary fibers: exact original necessities, finite flags, two AS4 classes.');Path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_witness_pole_complete.py').write_text(src)
