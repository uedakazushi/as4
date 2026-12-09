from pathlib import Path
flags=Path('work/2430_binary_T2_old_B_finite_flags.py').read_text();cover=Path('work/2431_binary_T2_old_B_candidate_cover.py').read_text();header=flags[:flags.index('results=[]')];header=header.replace("start=time.monotonic();ns=", "ROOT=Path(__file__).resolve().parents[1]\nfrom scalar_quarter_binary_T2_necessities import verify as verify_T2_necessities\nstart=time.monotonic();exception_report=verify_T2_necessities(ROOT);ns=").replace("runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py'", "runpy.run_path(str(ROOT/'code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py')");body=flags[flags.index('results=[]'):flags.index(" results.append({'case'")];body=body.replace("bb=e8(data['point_quadratic']", "bb=e8(point_input['point_quadratic']").replace("cc=e8(data['point_quadratic']", "cc=e8(point_input['point_quadratic']").replace("data['points']","point_input['points']").replace("data['ideal_point_subsets']","point_input['ideal_point_subsets']").replace("data['filtration']","point_input['filtration']").replace("data['full']","point_input['full']");header=header.replace('data=json.loads(gzip.decompress','point_input=json.loads(gzip.decompress')
inner=cover[cover.index(' from functools import lru_cache'):cover.index(' case_results.append(')];inner=inner.replace(" flag=next(c for c in flags['results']if c['case']==label);prime,im,tp,theta,rm,tm=flag['embedding_for_pivots_only']", " prime,im,tp,theta,rm,tm=embedding")
setup=' mu=Fr(mu);E=Fr;E.convert=lambda v:E(K.convert(v))\n'
seed=r'''
 # Work over the full cubic etale algebra Z³=f; each geometric root is covered.
 CubicAlgebra=ns['CubicAlgebra'];KA=CubicAlgebra(Fr,ff);z=KA.generator;zinv=(z**2)*KA(Fr.one/ff);assert z*zinv==KA.one
 seedv=[KA.zero]*12
 for j,c in Bv.items():seedv[j]=KA(c)
 for j,c in Fs.items():seedv[j]=z*KA(c)
 for j,c in Gs.items():seedv[j]=zinv*KA(c)
 seedv[11]=z;assert 3*seedv[1]+2*seedv[8]==KA.one
 CC=[[KA.zero]*12 for j in range(12)]
 for row,(i,j)in zip(N,ns['PAIRS']):CC[i][j]=sum((KA(c)*v for c,v in zip(row,seedv)),KA.zero);CC[j][i]=-CC[i][j]
 @lru_cache(None)
 def seedpf(ix):
  if not ix:return KA.one
  return sum((CC[ix[0]][ix[j]]*seedpf(ix[1:j]+ix[j+1:])*(-1 if j%2==0 else 1)for j in range(1,len(ix))),KA.zero)
 seedP=seedpf(tuple(range(6)));assert seedP
 # The norm of multiplication by P in the cubic algebra certifies every Z-root.
 Pmat=[]
 for e in range(3):Pmat.append((seedP*(z**e)).co)
 pdet=Fr.zero
 for perm in itertools.permutations(range(3)):
  term=Fr((-1)**sum(perm[a]>perm[b]for a in range(3)for b in range(a+1,3)))
  for a,b in enumerate(perm):term*=Pmat[a][b]
  pdet+=term
 assert pdet.norm()
 for i,j in itertools.combinations(range(6,12),2):assert not seedpf(tuple(range(6))+(i,j))
 frameK=[]
 for row in ns['frame'].tolist():
  entries=[]
  for j,co in enumerate(row):
   if co:entries.append((j,sum((Fr(K.from_sympy(c))*power(int(m[0]))for m,c in s.Poly(co,parameter,domain=s.QQ_I).terms()),Fr.zero)))
  frameK.append(entries)
 weights=[0,-1,2,1]
 for row in range(16):
  for col in range(16):
   ww=sum((KA(a)*CC[i][j]*KA(b)for i,a in frameK[row]for j,b in frameK[col]),KA.zero);a,b=divmod(row,4);c,d=divmod(col,4);exponent=2-sum(weights[j]for j in [a,b,c,d]);factor=z**exponent if exponent>=0 else zinv**(-exponent);assert KA(wd0[16*row+col])==ww*factor
 print('T2_ALL_CUBIC_SEEDS_ORIGINAL_15_PFAFFIANS_P_UNIT_ALL256_GL_PASS',label,flush=True)
 results.append({'case':label,'status':'PASS','eta_sign':sign,'r_square':'(1+18sign*i)/25','elliptic_Y':'2i'if sign==1 else'-2i','old_B_normalized_candidates':6,'finite_filtration':fil,'original_nonzero_pivot_norms':197,'original_A_identities':3,'D_by_full_J':True,'residual_rank':rank,'original_cubic_seed_border_Pfaffians':15,'original_cubic_seed_GL_coefficients':256,'cubic_P_unit_all_roots':True,'embedding_for_pivots_only':embedding})
 print('PASS T2_COMPLETE_OLD_B_CASE',label,'SECONDS',time.monotonic()-start,flush=True)
import hashlib
SLUG='scalar_quarter_two_point_balanced_nondeg_binary_exception_T2_complete'
necessary_path=ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_binary_necessity_certificate.json';necessary=json.loads(necessary_path.read_text());assert necessary['status']=='PASS'
necessary_input=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_necessity.json.gz';assert hashlib.sha256(necessary_input.read_bytes()).hexdigest()==necessary['input_sha256']
assert len(results)==2
report={'status':'PASS','scope':'ENTIRE closed binary t²=2 rank6 P-unit scalar-cyclic candidates: fourteen normalized tops, twelve AS4/HS4 and two extra tops with exact A4=37. Exactly TWO full AS4 isomorphism classes per Nakayama sign, full gradedAutGm. Not global classification.','parameter':'t=+sqrt2; -sqrt2 by full tflip','normalized_rank6_candidates':14,'normalized_AS4_candidates':12,'nonAS_candidates':2,'AS_classes_per_fixed_t_and_sign':2,'full_graded_Aut':'Gm','full_elliptic_invariants':['(2,2i)','(2,-2i)'],'exceptional_necessities_and_growth':exception_report,'old_B_cases':results,'AS_recognition':'Actual scalar-cyclic apolar finite Koszul filtration => apolar E quadratic=A!, hence original A AS4/HS4. No finite-Hilbert shortcut.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','input_dependencies':{name:hashlib.sha256((ROOT/'research_inputs'/name).read_bytes()).hexdigest()for name in ['scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json','scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz','scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz','scalar_quarter_two_point_balanced_nondeg_binary_exception_T2_witnesses.json.gz']},'limitations':['Other exceptional closed binary fibers and general xa²+yac corrections remain open.','Other strata/global coverage/independent audits remain open.','Only graded automorphism groups.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE_CLOSED_T2_FOURTEEN_TOPS_TWELVE_AS_TWO_CLASSES',time.monotonic()-start,flush=True)
'''
src=header+body+setup+inner+seed
for path in ['research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz','research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz','research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_necessity.json.gz']:src=src.replace("Path('"+path+"')","(ROOT/'"+path+"')")
src=src.replace('Exact numeric flags on both t²=7 fibers; auxiliary cycles may ramify.','Complete closed binary t²=2 fiber: fourteen tops, twelve AS4 candidates, two AS4 classes.')
Path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_exception_T2_complete.py').write_text(src)
