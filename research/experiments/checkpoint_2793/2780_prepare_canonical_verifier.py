import json,hashlib
from pathlib import Path
slug='scalar_quarter_two_point_balanced_nondeg_form_II_canonical_moduli';d=json.loads(Path('work/2779_moduli_descent.json').read_text());assert d['status']=='EXACT_ORIGINAL_CANONICAL_MODULI_DESCENT_PASS';base='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_surface_generic_AS.json';proved='certificates/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_surface_uniform_AS_certificate.json';data={k:v for k,v in d.items()if k not in['status','seconds','points']};data.update({'family_input':base,'family_input_sha256':hashlib.sha256(Path(base).read_bytes()).hexdigest(),'proved_AS_dependency':proved,'proved_AS_dependency_sha256':hashlib.sha256(Path(proved).read_bytes()).hexdigest(),'scope':'Explicit canonical presentation over the two isomorphism invariants alpha=x/r,beta=r^3, all candidate closed parameters Koszul AS4; not a classification of all original candidates.'});Path('research_inputs/'+slug+'.json').write_text(json.dumps(data,indent=2)+'\n')
src=Path('work/2779_moduli_descent.py').read_text();a=src.index("start=time.monotonic();src=");b=src.index("a,beta=s.symbols");head=src[:a];fresh=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_surface_uniform_AS.py').read_text();fa=fresh.index("x,r=s.symbols('x r'");fb=fresh.index('K=s.QQ_I.frac_field(x,r);ds=');fresh=fresh[fa:fb];head+='''ROOT=Path(__file__).resolve().parents[1]
SLUG='''+repr(slug)+'''
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['family_input','proved_AS_dependency']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
family=json.loads((ROOT/literal['family_input']).read_text());assert hashlib.sha256((ROOT/family['uniform_kernel_dependency']).read_bytes()).hexdigest()==family['uniform_kernel_dependency_sha256']
proved=json.loads((ROOT/literal['proved_AS_dependency']).read_text());assert proved['status']=='PASS_ALL_CANDIDATE_CLOSED_SIMULTANEOUS_SURFACE_KOSZUL_AS4'
'''
# Imports required by the fresh original polynomial cofactor reconstruction.
head=head.replace('import sys,json,time,itertools','import sys,json,time,itertools,hashlib\nfrom functools import lru_cache');head=head.replace('from flint import fmpq','from flint import fmpq,fmpq_mpoly_ctx');head=head.replace("sys.path.insert(0,'code')","sys.path.insert(0,str(Path(__file__).resolve().parent))\nfrom scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT\nfrom verify_cy_three_commutators_reduction import tensor_quad\nfrom verify_scalar_large_commutators import K as WEDGES\nfrom apolar_native_quadratic_filtration import Matrix")
body=src[b:src.index("cy=json.loads")];body=body.replace('print(\'ALL_96_ORIGINAL_RELATIONS_DESCENDED\',time.monotonic()-start,flush=True)','assert len(Rcan)==16 and all(len(row)==6 for row in Rcan)').replace("print('ALL_256_ORIGINAL_HIGHEST_COEFFICIENTS_DESCENDED',time.monotonic()-start,flush=True)",'assert len(Wcan)==256')
end='''for row,written in zip(Rcan,literal['R']):
 for co,word in zip(row,written):assert co==BM.from_sympy(s.sympify(word,locals={'alpha':a,'beta':beta,'I':s.I}))
for co,word in zip(Wcan,literal['W']):assert co==BM.from_sympy(s.sympify(word,locals={'alpha':a,'beta':beta,'I':s.I}))
# Projection and quotient parameters are checked independently of the coefficient table.
qa,qb,qc,qd=Y;qcan=[qa*qb,qa*qd,qb*qd-beta*qa*qa,qc*qd,qd*qd-beta*qa*qc,qb*qb+qb*qc+a*beta*qa*qa+beta*(a*a-1)*qa*qc/4]
for k,q in enumerate(qcan):
 expected=tensor_quad(q)
 for i,j in itertools.product(range(4),repeat=2):assert Rcan[4*i+j][k]+Rcan[4*j+i][k]==2*BM.from_sympy(expected[4*i+j])
H1=beta*(a+3)*(a*a-1)-8;H2=beta*(a+1)*(a-1)**2-8;delta=beta*(a*a-1)*H1*H2
assert s.expand(delta.subs({a:x/r,beta:r**3})-r*(x*x-r*r)*((x+3*r)*(x*x-r*r)-8)*((x+r)*(x-r)**2-8))==0
# Wdesc is a nonzero scalar multiple r² of the full generator transform of W.
assert any(Wcan);ii=BM.from_sympy(s.I);assert all(not(Wcan[RIGHT[j]]+ii*Wcan[j])for j in range(256))
report={'status':'PASS_EXACT_CANONICAL_TWO_INVARIANT_MODULI_PRESENTATION','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'relations_descended':96,'highest_coefficients_descended':256,'original_Pfaffians':15,'original_cyclic_coefficients':256,'generator_rescaling':'diag(1,r^-1,r^-1,r^-2)','relation_column_rescaling':'diag(r,r²,r³,r³,r4,r²)','highest_scalar_power':2,'candidate_open':str(delta),'full_isomorphisms':'Canonical(alpha,beta)~Canonical(alpha_prime,beta_prime) iff alpha_prime=alpha and beta_prime=beta','Aut_gr':'Gm','AS_reason':'Every allowed closed pair becomes the proved original surface after adjoining r with r³=beta. Both generator and relation-column changes are invertible; Koszul AS4 and the Hilbert series descend faithfully. No cube root occurs in the final defining coefficients.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Explicit family only; full original candidate coverage, global classification and independent audit remain open.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print('PASS_EXACT_CANONICAL_MODULI_PRESENTATION',time.monotonic()-start,flush=True)
'''
Path('code/verify_'+slug+'.py').write_text(head+fresh+body+end)
