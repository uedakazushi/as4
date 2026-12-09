from pathlib import Path
import json,gzip,hashlib
root=Path('.');slug='scalar_quarter_two_point_balanced_nondeg_binary_complete'
ranks=[]
for label,degree in [(1,2),(1,3),(8,2),(8,3),(13,2),(13,3),(22,2),(23,2),(25,1),(25,2),(31,1),(31,2),(36,1)]:
 ranks.append(json.loads(gzip.decompress(Path(f'work/2491_raw_rank_{label}_{degree}.json.gz').read_bytes())))
res=json.loads(gzip.decompress(Path('work/2494_binary_residual_raw_norm_gcd.json.gz').read_bytes()))
ring=json.loads(Path('work/2495_binary_regular_ring_audit.json').read_text())
tags=['zero','one','ramification','auxiliary_ramification','exception_T2','coordinate_pole','ell_ramification','witness_pole','denominator_pole','mu_zero']
deps=['certificates/scalar_quarter_two_point_balanced_nondeg_binary_'+tag+'_complete_certificate.json'for tag in tags]
deps+=['certificates/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open_certificate.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz','certificates/scalar_quarter_two_point_balanced_nondeg_binary_necessity_certificate.json','certificates/scalar_quarter_two_point_balanced_nondeg_binary_generic_complete_certificate.json']
bundle={'raw_ideal_ranks':ranks,'residual':res,'regular_ring':ring,'closed_catalog_tags':tags,'proved_dependencies':{p:hashlib.sha256(Path(p).read_bytes()).hexdigest()for p in deps},'T1_alignment':json.loads(Path('work/2497_binary_closed_catalog_alignment.json').read_text())}
ip=Path('research_inputs')/(slug+'.json.gz');ip.write_bytes(gzip.compress(json.dumps(bundle,separators=(',',':')).encode(),9,mtime=0))
setup=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.py').read_text();setup=setup[setup.index('import sys,'):setup.index('prime,im,')];setup=setup.replace('from flint import fmpq,nmod_mat','from flint import fmpq,fmpq_poly,nmod_mat');setup+='\nwd=[lift8(lift4(c))for c in ns["descended"]]\npd=data\nfamily=ns\n'
probe=Path('work/2491_binary_raw_minor_probe.py').read_text();func=probe[probe.index('def upoly'):probe.index('# Degree one')];func=func.replace('norm_polynomial(co):','norm_polynomial(co,depth=4):').replace('range(4):co=co.norm()','range(depth):co=co.norm()').replace('determinant(mm):','determinant(mm,field=Q):').replace('det=Q.one','det=field.one').replace('return Q.zero','return field.zero').replace('=Q.zero','=field.zero')
raw=probe[probe.index('if degree_id==1:'):probe.index('mod_rows=')];raw='def raw_ideal(label_id,degree_id):\n'+''.join(' '+line+'\n'for line in raw.splitlines())+' return raw_rows,ncols\n'
low="TT=t*t;low_expr=t*(TT-1)*(TT-2)*(TT-4)*(4*TT-7)*(TT-7)*(TT*TT-25*TT+36)*(625*TT*TT-3074*TT+7921)*(TT*TT-8*TT+25)*(TT*TT-4*TT+9)*(TT*TT-20*TT+28)\n"
header='''"""Entire closed binary projection classification, using proved generic and closed lemmas.

Recomputes all new uniform minor norms, their gcds, and coefficient-ring audits.
Previously proved generic flag containments/upper ranks and the ten closed-fiber
classifications are explicit SHA-pinned theorem dependencies, not replayed here.
General x*a²+y*a*c corrections and the global classification remain open.
"""\n'''
body='''
SLUG='scalar_quarter_two_point_balanced_nondeg_binary_complete'
ip=ROOT/'research_inputs'/(SLUG+'.json.gz');witness=json.loads(gzip.decompress(ip.read_bytes()))
for filename,digest in witness['proved_dependencies'].items():
 assert hashlib.sha256((ROOT/filename).read_bytes()).hexdigest()==digest,filename
ref=json.loads((ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open_certificate.json').read_text())
assert ref['status']=='PASS' and ref['input_sha256']==hashlib.sha256((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz').read_bytes()).hexdigest()
subsets={int(j):ids for j,ids in pd['ideal_point_subsets'].items()}
LOW=upoly(B(low_expr).real)
assert enc(LOW)==witness['regular_ring']['LOW_coefficients_ascending']
rank_results=[]
for case in witness['raw_ideal_ranks']:
 label_id=case['label'];degree_id=case['degree'];raw_rows,ncols=raw_ideal(label_id,degree_id)
 assert [len(raw_rows),ncols]==case['shape']
 assert case['expected_generic_rank']==ref['filtration']['ideal_dimensions'][str(label_id)][degree_id]
 running=None
 for rec in case['trials']:
  rows=rec['selected_rows'];cols=rec['selected_columns'];assert len(rows)==len(cols)==case['expected_generic_rank']
  num,den=norm_polynomial(determinant([[raw_rows[i][j]for j in cols]for i in rows]))
  extra=strip_low(num);running=extra if running is None else monic(running.gcd(extra))
  assert enc(num)==rec['norm_numerator'] and enc(den)==rec['norm_denominator']
  assert enc(extra)==rec['norm_extra_after_LOW'] and enc(running)==rec['running_extra_gcd']
 assert running.degree()==0
 rank_results.append({'label':label_id,'degree':degree_id,'rank':case['expected_generic_rank'],'exact_minors':len(case['trials']),'extra_gcd':'1'})
 print('PASS_UNIFORM_RAW_IDEAL_RANK',label_id,degree_id,'SECONDS',time.monotonic()-start,flush=True)
# Literal subset and conjugation reductions supply the remaining Hilbert entries.
assert points[4]==[c.conjugate()for c in points[2]] and points[5]==[c.conjugate()for c in points[3]]
assert all(points[j][0]==Q.one for j in range(2,6))
for big,small in [(36,22),(22,8),(23,13),(25,8),(31,15)]:assert set(subsets[small])<=set(subsets[big])
for I,(J,p,Targ) in ref['filtration']['colon_table'].items():
 ih=ref['filtration']['ideal_dimensions'][I];jh=ref['filtration']['ideal_dimensions'][str(J)];th=ref['filtration']['ideal_dimensions'][str(Targ)]
 assert ih[1]-jh[1]==1 and set(subsets.get(J,[]))<=set(subsets[int(I)])
 for j in range(4):assert th[j]==ref['filtration']['dimensions'][j]-ih[j+1]+jh[j+1]
 assert th[4]==1
'''
ringcode=Path('work/2495_binary_regular_ring_audit.py').read_text();ringcode=ringcode[ringcode.index('def components'):ringcode.index('report=')]
ringcode=ringcode.replace('start_audit','start').replace('strip(upoly(', 'strip_low(upoly(').replace('strip(num)', 'strip_low(num)').replace('strip(den)', 'strip_low(den)')
body+='\n'+ringcode+'''\nassert checked==witness['regular_ring']['unique_input_base_denominators_checked']
assert units==witness['regular_ring']['unit_norms']
'''
# Residual Pfaffian matrix from original N(t), without finite-field rank discovery.
rr=Path('work/2494_binary_residual_raw_probe.py').read_text();rr=rr[rr.index('for name in'):rr.index('prime,em,')];rr=rr.replace("Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz')","(ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz')")
body+='\nfrom functools import lru_cache\n'+rr+'''
Pphi=sum((c*f**((a-b)//3)for(a,b),c in P2.items()),F.zero);assert Pphi*f==family['P'].co[0]
raw_rows=[[q.get(m,F.zero)for m in mon2]for q in two]
assert len(raw_rows)==witness['residual']['source_rows'] and [list(m)for m in mon2]==witness['residual']['monomials']
running=None
for rec in witness['residual']['trials']:
 rows=rec['rows'];cols=rec['columns'];assert len(rows)==len(cols)==9
 num,den=norm_polynomial(determinant([[raw_rows[i][j]for j in cols]for i in rows],F),2)
 extra=strip_low(num);running=extra if running is None else monic(running.gcd(extra))
 assert enc(num)==rec['norm_numerator'] and enc(den)==rec['norm_denominator']
 assert enc(extra)==rec['extra_norm'] and enc(running)==rec['running_extra_gcd']
assert running.degree()==0
print('PASS_UNIFORM_ORIGINAL_RESIDUAL_RANK_NINE',time.monotonic()-start,flush=True)
'''
# The old T1 representative uses a different kernel; align actual ambient tensors.
align=Path('work/2497_binary_closed_catalog_alignment.py').read_text();align=align[align.index('record=json.loads'):align.index("print('T1_CATALOG_ALIGNMENT'")];align=align.replace("Path('research_inputs/", "(ROOT/'research_inputs/").replace("Path('certificates/", "(ROOT/'certificates/")
# Parentheses are already matched by the original Path(...) calls.
body+='\nfrom sympy.polys.matrices import DomainMatrix as DM\n'+align+'''\nassert mu==K.zero and Y==K.convert(3)
closed={}
for tag in witness['closed_catalog_tags']:
 filename='certificates/scalar_quarter_two_point_balanced_nondeg_binary_'+tag+'_complete_certificate.json'
 cert=json.loads((ROOT/filename).read_text());assert cert['status']=='PASS';closed[tag]={'status':'PASS','dependency_sha256':witness['proved_dependencies'][filename]}
# Exact low-divisor coverage: each factor has its already-proved closed theorem.
z=s.Symbol('z');lowT=[z,z-1,z-2,z-4,4*z-7,z-7,z*z-25*z+36,625*z*z-3074*z+7921,z*z-8*z+25,z*z-4*z+9,z*z-20*z+28]
assert s.Poly(low_expr,t)==s.Poly(t*s.prod(q.subs(z,t*t)for q in lowT[1:]),t)
assert all(s.gcd(a,b)==1 for j,a in enumerate(lowT)for b in lowT[j+1:])
for T0,Y0 in [(4,0),(1,-3),(4+3*s.I,-15*s.I),(4-3*s.I,15*s.I)]:assert s.expand(Y0*Y0-T0*(T0-4)*(4*T0-7))==0
report={'status':'PASS','scope':'ENTIRE finite closed nondegenerate binary projection family Q=b²+c²+tbc, t²!=4, for each scalar Nakayama sign. General xa²+yac corrections and global classification remain open.','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'uniform_rank_certificates':rank_results,'uniform_residual_rank':9,'uniform_residual_exact_minors':len(witness['residual']['trials']),'regular_ring_unique_denominators':checked,'regular_ring_unit_norms':units,'generic_flag_dependency_sha256':witness['proved_dependencies']['certificates/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open_certificate.json'],'specialization_argument':'Finite locally free apolar algebra and constant ranks of all finite-flag ideals; generic colon containments extend in locally free quotients, and Hilbert-dimension equalities prove every closed colon equality. No infinite intersection of Tor opens.','closed_fiber_dependencies':closed,'T1_actual_kernel_alignment_Y':'3','full_isomorphism_parameters':'Y²=T(T−4)(4T−7), affine, excluding (4,0),(1,−3),(4+3i,−15i),(4−3i,+15i)','full_graded_Aut':'Gm','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Global classification, general xa²+yac corrections, other strata and independent audits remain open.','Only graded automorphism groups; ordinary isomorphism existence uses Bell–Zhang.','Generic flag and closed-fiber results are explicit proved SHA-pinned dependencies, not replayed by this verifier.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n')
print('PASS_ENTIRE_CLOSED_BINARY_PROJECTION_CLASSIFICATION',time.monotonic()-start,flush=True)
'''
out=Path('code')/('verify_'+slug+'.py');out.write_text(header+setup+low+func+raw+body)
print(out,ip,ip.stat().st_size)
