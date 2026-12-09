from pathlib import Path
import json,gzip,hashlib
flags=json.loads(Path('work/2485_binary_Cmu_exact_flags.json').read_text());assert flags['status']=='PASS';ip='scalar_quarter_two_point_balanced_nondeg_binary_mu_zero_witness.json.gz';literal={'scope':'Additional closed Cmu quartic t4−20t²+28: exact originalP*LB*D witness, good large-prime embeddings for finite original flags','quad_witness':json.loads(gzip.decompress(Path('work/2482_binary_Cmu_LBD_exact_witness.json.gz').read_bytes())),'pivot_embeddings':{c['case']:c['embedding']for c in flags['cases']},'original_input_sha256':hashlib.sha256(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_bytes()).hexdigest()};Path('research_inputs/'+ip).write_bytes(gzip.compress(json.dumps(literal,separators=(',',':')).encode(),9,mtime=0))
source=Path('work/2484_binary_Cmu_candidate_cover.py').read_text();imports=source[:source.index('start=time.monotonic();ns=')];body=source[source.index('K=s.QQ.algebraic_field'):];body=body.replace("Path('research_inputs/","(ROOT/'research_inputs/")
i=body.index(" Path('work/2484_binary_Cmu_candidate_cover.json')");end=body.index("\n print('PASS CLOSED_Cmu_SIX_CANDIDATES_IN_CASE'",i);body=body[:i]+body[end:];i=body.index("print('PASS ENTIRE_CLOSED_Cmu");body=body[:i]+'return case_results\n';body=body.replace(' assert sum((c*ff**((a-b)//3)for(a,b),c in P2.items()),E.zero)',' Pvalue=sum((c*ff**((a-b)//3)for(a,b),c in P2.items()),E.zero);assert Pvalue.norm()');body=body.replace(" MM=[[param(c)for c in row]for row in ns['M']];AA=", " MM=[[param(c)for c in row]for row in ns['M']];assert all(not MM[i][j]for i in [1,2,8,9]for j in [0,3,4,5,6,7,10,11]);AA=")
helper=imports+'\ndef verify_cover(ns,ROOT):\n start=time.monotonic()\n'+''.join(' '+line+'\n'if line else'\n'for line in body.splitlines())
source=Path('code/scalar_quarter_binary_A0_exact_necessities.py').read_text();bfun=source[source.index('def verify_B(ROOT,literal):'):];i=bfun.index(' # Exact finite-chart formulas');bfun=bfun[:i];bfun=bfun.replace("saved=literal['new_B_quad']","saved=literal").replace('25*c','20*c').replace('36*c','28*c');i=bfun.index(' T=v[12]**2;D=');end=bfun.index(';target=reduceA(',i);bfun=bfun[:i]+" T=v[12]**2;D=3*v[1]+2*v[8];LB=4*v[2]+4*(T-6)*v[9]+v[12]*(T-6)*D;quad=reduceA(LB*D)"+bfun[end:]
bfun+=r'''
 T=s.Symbol('T');M=s.Poly(T*T-20*T+28,T);A=T*T-25*T+36;B=T*T-23*T+40
 def red(q):
  num,den=s.cancel(q).as_numer_denom();return(s.Poly(num,T)*s.invert(s.Poly(den,T),M)).rem(M).as_expr()
 assert red(B+3*(T-4))==0
 for m,rs,etasign in [(0,1-T,-1),((T-19)/2,59*T-1091,1)]:
  assert red(16*A*T*m*m+8*T*B*m)==0
  assert red((T-4)*(T*T-8*T+10+4*T*(T-8)*m)/(2*A)-rs)==0
  assert red((-B+3*etasign*(T-4))/(4*A)-m)==0
 for unit in [T,T-2,T-4,A,B,625*T*T-3074*T+7921,T-1,T-19,59*T-1091]:assert s.gcd(s.Poly(unit,T),M).degree()==0
 print('PASS CLOSED_Cmu_ORIGINAL_P_LB_D_WITNESS_AND_EXACT_FOUR_B_GEOMETRY',flush=True)
 return {'original_P_LB_D_identity':1,'quartic':'t4−20t²+28','D1_covers_all_B':True,'B_points':4,'mu_values':['0','t(T−19)/2'],'r_squares':['1−T','59T−1091']}
''';helper+='\n'+bfun;Path('code/scalar_quarter_binary_mu_zero_necessities.py').write_text(helper)
source=Path('work/2485_binary_Cmu_exact_flags.py').read_text();source=source.replace('import sys,json,gzip,runpy,time,itertools','import sys,json,gzip,runpy,time,itertools,hashlib\nfrom functools import lru_cache');source=source.replace("start=time.monotonic();ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py'", "ROOT=Path(__file__).resolve().parents[1]\nstart=time.monotonic();ns=runpy.run_path(str(ROOT/'code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py')");pos=source.index('pd=json.loads');source=source[:pos]+"literal_path=ROOT/'research_inputs/"+ip+"';literal=json.loads(gzip.decompress(literal_path.read_bytes()))\nassert hashlib.sha256((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_bytes()).hexdigest()==literal['original_input_sha256']\nfrom scalar_quarter_binary_mu_zero_necessities import verify_B,verify_cover\nnecessary_report={'B':verify_B(ROOT,literal['quad_witness']),'cover':verify_cover(ns,ROOT)}\n"+source[pos:];source=source.replace("Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz')","(ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz')")
i=source.index(' frame=[[(j,param(co,True))');seed=r'''
 @lru_cache(None)
 def seedpf(ix):
  if not ix:return KA.one
  return sum((CC[ix[0]][ix[j]]*seedpf(ix[1:j]+ix[j+1:])*(-1 if j%2==0 else 1)for j in range(1,len(ix))),KA.zero)
 PP=seedpf(tuple(range(6)))
 for i,j in itertools.combinations(range(6,12),2):assert not seedpf(tuple(range(6))+(i,j))
 pmat=[(PP*z**j).co for j in range(3)];pdet=R.zero
 for perm in itertools.permutations(range(3)):
  term=R((-1)**sum(perm[a]>perm[b]for a in range(3)for b in range(a+1,3)))
  for a,b in enumerate(perm):term*=pmat[a][b]
  pdet+=term
 assert pdet.norm()
''';source=source[:i]+seed+source[i:]
i=source.index(' embedding=None');end=source.index(' relations=[[wq',i);source=source[:i]+r'''
 prime,im,tp,kk,rm,dm,tm=literal['pivot_embeddings'][label];embedding=literal['pivot_embeddings'][label]
 assert s.isprime(prime)and im*im%prime==prime-1 and (tp**4-20*tp*tp+28)%prime==0 and kk%prime==(im+tp)%prime
 def sampleK(co):
  out=0
  for a in co.to_list():out=(out*kk+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
  return out
 def sampleR(co):return(sampleK(co.a)+rm*sampleK(co.b))%prime
 def sampleG(co):return(sampleR(co.a)+dm*sampleR(co.b))%prime
 def sample(co):return(sampleG(co.a)+tm*sampleG(co.b))%prime
 assert rm*rm%prime==sampleK(S)and dm*dm%prime==sampleR(G.square)and tm*tm%prime==sampleG(DD)
'''+source[end:]
i=source.index(" results.append({'case'");source=source[:i]+r'''
 results.append({'case':label,'status':'PASS','mu':'0'if label=='mu_zero'else't(T−19)/2','r_square':'1−T'if label=='mu_zero'else'59T−1091','original_GL_coefficients':256,'original_seed_border_Pfaffians':15,'original_P_unit_all_cubic_roots':True,'original_point_edges':4,'verified_nonzero_pivot_norms':197,'filtration':fil,'embedding_for_pivots_only':embedding});print('PASS EXACT_Cmu_FULL_FINITE_KOSZUL_FLAG',label,'SECONDS',time.monotonic()-start,flush=True)
SLUG='scalar_quarter_two_point_balanced_nondeg_binary_mu_zero_complete'
necessary_path=ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_binary_necessity_certificate.json';necessary=json.loads(necessary_path.read_text());assert necessary['status']=='PASS'
necessary_input=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_necessity.json.gz';assert hashlib.sha256(necessary_input.read_bytes()).hexdigest()==necessary['input_sha256']
assert len(results)==2 and len(necessary_report['cover'])==2
report={'status':'PASS','scope':'ENTIRE closed T²−20T+28=0 binary projection fibers: exactly12 normalized P-unit rank6 scalar-cyclic tops per fixedt, ALL AS4/HS4, TWO full classes per Nakayama sign, full gradedAutGm. Includes mu0; additional original PLBD witness restores LB0. Not global classification.','T_values':'10±6√2','Y_values':'±(8T−14)','normalized_closed_candidates_per_fixed_t':12,'AS_classes_per_fixed_t_and_sign':2,'full_graded_Aut':'Gm','original_necessities_and_cover':necessary_report,'finite_flags':results,'input_sha256':hashlib.sha256(literal_path.read_bytes()).hexdigest(),'AS_recognition':'ExactscalarcyclicapolarfiniteKoszulfiltration=>Equadratic=A!=>originalAS4HS4;nofiniteHshortcut.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','input_dependencies':{name:hashlib.sha256((ROOT/'research_inputs'/name).read_bytes()).hexdigest()for name in ['scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json','scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz','scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz']},'limitations':['Highdegree generic pivotnorm/rankminor exception factors remain unclassified; noallclosedbinaryclaim.','General xa²+yac corrections and other globalstrata/coverage/audits remain open.','Only graded automorphism groups.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE_CLOSED_Cmu_QUARTIC_TWELVE_AS_TWO_CLASSES',time.monotonic()-start,flush=True)
''';Path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_mu_zero_complete.py').write_text(source)
