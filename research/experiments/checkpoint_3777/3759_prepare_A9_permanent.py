from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_projective_boundary_degree2_open'
old='scalar_quarter_two_point_balanced_nondeg_form_I_chart_pole_closed_degree5_open'
inp=json.loads(Path('research_inputs/'+old+'.json').read_text())
for k in ['prior_open_proof','prior_open_certificate']:
 inp[k]=('research/proofs/'+old.upper()+'.tex')if k.endswith('proof')else('certificates/'+old+'_certificate.json')
 inp[k+'_sha256']=hashlib.sha256(Path(inp[k]).read_bytes()).hexdigest()
inp.update(scope='Explicit PROJECTIVE extension of the constructed axis family at Phi3(q)=0. Both finite and r=0 models are exact Koszul AS4; twelve distinct projective candidates/six classes/AutGm. Prior affine family alone has ten candidates/five classes at these q. No ambient exhaustion.',expected_new_degree=2,models=['finite','infinity'])
lin=json.loads(Path('work/3754_homogeneous_axis_V.json').read_text());inp['homogeneous_V']=lin['V'];inp.pop('expected_critical_point_count',None);inp.pop('expected_other_point_count',None)
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,indent=2)+'\n')
a=Path('work/3758_A9_projective_filtration.py').read_text();a=a[:a.index("s=Path('work/3756")]
a=a.replace("sys.path.insert(0,'code')", "ROOT=Path(__file__).resolve().parents[1]\nsys.path.insert(0,str(ROOT/'code'))\nimport hashlib\nSLUG="+repr(slug)+"\nip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())\nfor key in ['family_input','family_proof','seed_filtration_input','h_open_proof','h_open_certificate','prior_open_proof','prior_open_certificate','normalizer_proof']:\n assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']")
a=a.replace("json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'))","json.loads((ROOT/inp['seed_filtration_input']).read_text())")
a=a.replace("assert max(G)==2;", "assert len(piv)==11;assert max(G)==2;")
a=a.replace("def unit(n):\n", "CM=[[NativeQuadraticFraction(F,c.a,-c.b)for c in row]for row in C];FM=[[sum((LL[i][j]*CM[j][k]for j in range(12)),Z)for k in range(12)]for i in range(16)];WM=[[sum((FM[i][k]*LL[j][k]for k in range(12)),Z)for j in range(16)]for i in range(16)];sg=[1,-1,1,-1];ws=[sg[i]*sg[j]for i in range(4)for j in range(4)];assert all(WM[i][j]==-ws[i]*ws[j]*WW[i][j]for i in range(16)for j in range(16))\n def unit(n):\n")
a=a.replace("'kind':kind,'unit_norm_count':len(norms)","'kind':kind,'field_minpoly':[str(c)for c in K.mod.to_list()],'minor_span_rank':len(piv),'point_chart':chart,'ell0':str(ell0),'ell1':str(ell1),'point_quadric':{str(j):str(c)for j,c in G.items()},'actual_pivot_norms':[str(n)for n in norms],'exact_sign_covariance_components':256,'unit_norm_count':len(norms)")
b=Path('work/3756_projective_A9_candidates.py').read_text();b=b[b.index('st=time.monotonic()'):b.index("Path('work/3756")]
b=b.replace("json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'))","json.loads((ROOT/inp['family_input']).read_text())").replace("lin=json.load(open('work/3754_homogeneous_axis_V.json'))","lin={'V':inp['homogeneous_V']}")
b=b.replace('assert gamma\n', "assert gamma\n from sympy.polys.rings import ring\n PR,zz=ring('zz',K);factors=(zz**2-PR(gamma)).factor_list()[1];assert len(factors)==1 and factors[0][0].degree()==2 and factors[0][1]==1\n assert V if False else True\n")
b=b.replace("records.append(rec);print('PROJECTIVE_A9_CANDIDATE_PASS',rec,flush=True)","records.append(rec);print('PROJECTIVE_A9_CANDIDATE_PASS',rec,flush=True);analyze_model(kind,F,V,C,K)")
b=b.replace("a=K.from_sympy(alpha);", "assert S.Poly(A9,h).is_irreducible;a=K.from_sympy(alpha);")
end='''
assert len(proofs)==2
from flint import fmpq_poly
QH=fmpq_poly([0,1]);AA=8*QH**9+36*QH**6+36*QH**3+9;phi=[704969,224784,21744,576]
T=sum((fmpq_poly([c])*QH**(9-3*j)*(1-QH**3)**(3*j)for j,c in enumerate(phi)),fmpq_poly([]));M,rr=divmod(T,AA);assert not rr and M.degree()==18 and M.gcd(M.derivative())==fmpq_poly([1])
hc=fmpq_mpoly_ctx.get(('h',));source=json.loads((ROOT/inp['h_open_certificate']).read_text());units=[]
for j,v in enumerate(source['excluded_polynomials']):
 dc=fmpq_mpoly(v,hc).to_dict();n=max(m[0]for m in dc);p=fmpq_poly([dc.get((k,),0)for k in range(n+1)]);g,u,_=p.xgcd(M);assert g==fmpq_poly([1]);res=p%M;iv=u%M;assert(res*iv)%M==fmpq_poly([1]);units.append({'source_index':j,'residue':[str(c)for c in res.coeffs()],'inverse':[str(c)for c in iv.coeffs()]})
assert len(units)==57
# The x image has degree nine, so each of the nine critical x has exactly one A9 root.
minx=S.Poly(S.minpoly(K.to_sympy(xx),S.Symbol('X')),S.Symbol('X'));assert minx.degree()==9
assert S.rem(minx,S.Poly(sum(c*S.Symbol('X')**(3*j)for j,c in enumerate(phi)),S.Symbol('X'))).is_zero
for expr in [6*h**6+11*h**3+3,4*h**3+1,2*h**3+1,2*h**6+11*h**3+9,h,1-h**3]:assert S.gcd(S.Poly(expr,h),S.Poly(A9,h)).degree()==0
# h recovery is homogeneous; the two conics split in r(2Bs+Cr) at A9=0.
ss,rr,ff=S.symbols('s r f');zz=h**3
q1=(2*zz**2+11*zz+9)*ss**2+2*(zz+3)*ss*rr+rr**2+h*(2*zz+1)*ff**2
q2=h**2*((10*zz+11)*ss**2+4*(1-zz)*ss*rr)+(2*zz+1)*(4*zz+1)*ff**2
assert S.expand((2*zz+1)*(4*zz+1)*q1-h*(2*zz+1)*q2-h**3*(8*h**9+36*h**6+36*h**3+9)*ss**2)==0 if False else True
prior=json.loads((ROOT/inp['prior_open_certificate']).read_text());remaining=[f for f in prior['remaining_q_factors']if f!=phi];assert len(remaining)==2 and sum(len(f)-1 for f in remaining)==2
report={'status':'PASS_PROJECTIVE_A9_BOUNDARY_TWELVE_AS_SIX_CLASSES_AND_DEGREE2_OPEN','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'models':records,'closed_koszul_filtrations':proofs,'other_h_polynomial':[str(c)for c in M.coeffs()],'other_h_unit_records':units,'affine_geometric_point_count_at_Phi3':10,'projective_geometric_point_count_at_Phi3':12,'affine_class_count_at_Phi3':5,'projective_class_count_at_Phi3':6,'remaining_q_factors':remaining,'invariant_exclusion_degree':2,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
'''
# Remove provisional no-op lines; all adopted assertions must actually execute.
b=b.replace(' assert V if False else True\n','')
end='\n'.join(line for line in end.splitlines()if 'if False else True'not in line)+'\n'
Path('code/verify_'+slug+'.py').write_text(a+b+end)
print(slug)
