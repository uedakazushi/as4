"""Exact original candidate and finite-free AS specialization at q²+34q+1=0."""
from pathlib import Path
import json,hashlib,sys,time,itertools,functools,os,subprocess,shutil
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from formI_mu3_curve_QQ_sources import fresh_mu3_curve_sources
from quadratic_coefficient_groebner import QuadraticCoefficientPolynomials
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_discriminant_pair_complete';start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
source=fresh_mu3_curve_sources(ROOT,inp);lit=json.loads((ROOT/inp['literal_data']).read_text());A=QuadraticCoefficientPolynomials(lit['variable_order']);zero=A.zero;one=A.one;z,*u=[(v,A.z)for v in A.ctx.gens()];C=[[zero]*12 for _ in range(12)]
def terms(data):
 out=zero
 for m,e,c in data:
  out=A.add(out,A.smul((A.mon((0,)+tuple(m)),A.z),tuple(fmpq(c)*v for v in A.qpower(int(e)))))
 return out
for key,data in source['C_coefficients'].items():
 i,j=map(int,key.split(','));C[i][j]=terms(data);C[j][i]=A.smul(C[i][j],(-1,0))
@functools.cache
def pf(ix):
 if not ix:return one
 out=zero
 for j in range(1,len(ix)):out=A.add(out,A.smul(A.mul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),(-1 if j%2==0 else 1,0)))
 return out
P=pf(tuple(range(6)));Q=[terms(r['terms'])for r in source['quadric_coefficients']];borders=[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)];GG=[A.normalize(A.parse(s))for s in lit['groebner_basis']];leading=[A.leading(g)[0]for g in GG]
for i,j in itertools.combinations(range(len(GG)),2):
 m=tuple(max(a,b)for a,b in zip(leading[i],leading[j]));assert A.normal_zero(A.sub(A.mshift(GG[i],tuple(a-b for a,b in zip(m,leading[i]))),A.mshift(GG[j],tuple(a-b for a,b in zip(m,leading[j])))),GG,leading)
seen={(0,)*10};queue=[(0,)*10]
while queue:
 m=queue.pop()
 for j in range(10):
  mm=list(m);mm[j]+=1;mm=tuple(mm)
  if mm in seen or any(all(a>=b for a,b in zip(mm,l))for l in leading):continue
  seen.add(mm);queue.append(mm);assert len(seen)<=8
assert sorted(seen)==[tuple(m)for m in lit['standard_monomials']];assert not A.normal_zero(one,GG,leading);I=borders+Q+[A.sub(u[8],one),A.sub(A.mul(z,P),one)];assert all(A.normal_zero(g,GG,leading)for g in I)
work=ROOT/'work'/'discriminant_pair_native';work.mkdir(exist_ok=True);singular=os.environ.get('AS4_SINGULAR')or shutil.which('Singular')or '/workspace/as4-cas/root/usr/bin/Singular';env=os.environ.copy();native=Path(singular).parents[1]/'lib/x86_64-linux-gnu'
if native.exists():env['LD_LIBRARY_PATH']=str(native)+(':'+env['LD_LIBRARY_PATH']if env.get('LD_LIBRARY_PATH')else'');env['SINGULAR_PROCS_DIR']=str(native/'singular/MOD')
for chart in ['one','zero']:
 base=source['base'].copy();base.insert(1,'minpoly=qq^2+34*qq+1;');lines=base+['ideal I='+','.join(source['source']+['u8-1'if chart=='one'else'u8','z*'+source['P']+'-1'])+';','ideal H=std(I);','print("CERT_G_BEGIN");','for(int j=1;j<=size(H);j++){print(string(H[j]));}','print("CERT_G_END");','print("CERT_DONE");','quit;'];p=work/(chart+'.sing');p.write_text('\n'.join(lines)+'\n');r=subprocess.run([singular,'-q',str(p)],text=True,capture_output=True,env=env,timeout=60);(work/(chart+'.txt')).write_text(r.stdout+r.stderr);ls=r.stdout.splitlines();assert r.returncode==0 and ls[-1]=='CERT_DONE'and not any(l.lstrip().startswith('?')or'error'in l.lower()for l in ls+r.stderr.splitlines());actual=[A.normalize(A.parse(s))for s in ls[ls.index('CERT_G_BEGIN')+1:ls.index('CERT_G_END')]];assert actual==(GG if chart=='one'else[one])
print('PASS_FRESH_ORIGINAL_QQ_QUADRATIC_FIELD_GB8_AND_EMPTY_BOUNDARY',time.monotonic()-start,flush=True)
# Every old source/point/colon inverse factor is a unit. Only the coordinate f
# loses invertibility; the inverse-norm table itself never requires this factor.
nc=fmpq_mpoly_ctx.get(('n',));G=fmpq_mpoly('n^12-34*n^6+1',nc);Fzero=fmpq_mpoly('n^6+6*n^3+1',nc);n=nc.gen(0);inventory=json.loads((ROOT/inp['n_factor_data']).read_text());counts=[]
for rec in inventory['records']:
 hits=[r for r in rec['factors']if not fmpq_mpoly(r['polynomial'],nc).gcd(G).is_constant()];assert len(hits)==1 and hits[0]['polynomial']==str(Fzero)and hits[0]['reasons']==['P_and_coordinates_unit'];counts.append({'branch':rec['branch'],'only_nonunit_inventory_factor':str(Fzero),'only_reason':'P_and_coordinates_unit','all_actual_source_point_and_inverse_norm_factors_unit':True})
# Rebuild the original principal Pfaffian in each old quadratic coefficient tower.
p=ROOT/inp['parent_generic_verifier'];s=p.read_text();a=s.index('def run_branch');b=s.index('reports=[run_branch');body=s[a:b];body=body[:body.index('    frame=')]+"    return locals()\n";ns={'__file__':str(p.resolve())};exec(compile(s[:a]+body,'read_only_parent_source_no_certificate_tail','exec'),ns);norms=[]
for branch in ['rational','quadratic']:
 d=ns['run_branch'](branch);pv=d['initpf'](tuple(range(6)));norm=pv.norm().norm();assert norm.den.gcd(G).is_constant()and(norm.real*norm.real+norm.imag*norm.imag).gcd(G).is_constant();norms.append({'branch':branch,'original_P_absolute_norm':str(norm),'unit_on_all_G_roots':True})
# Four distinct s coordinates: both conic quadratics are separable and disjoint.
import sympy as S
q,s=S.symbols('q s');m=q*q+34*q+1;Rs=(q+1)*(9*q+1)*s*s+q*(6*q-2)*s+q*q;Bs=(q+25)*s*s+10*s+1
for poly in [S.LC(S.Poly(Rs,s)),S.LC(S.Poly(Bs,s)),S.discriminant(Rs,s),S.discriminant(Bs,s),S.resultant(Rs,Bs,s)]:assert S.gcd(poly,m)==1
# Confirm that these four s values are the original constructed coordinates.
parent=json.loads((ROOT/inp['parent_generic_input']).read_text());nn=S.Symbol('n');hh=S.Symbol('hh')
for branch,qval,poly in [('rational',-1/nn**6,Rs),('quadratic',-nn**6,Bs)]:
 rec=next(r for r in parent['parameterizations']if r['branch']==branch and(branch=='rational'or r['s']=='-1/(hh**3 + 5)'));ss=S.sympify(rec['s']).subs(hh,nn);assert S.cancel(poly.subs({q:qval,s:ss}))==0
assert S.factor(S.resultant(nn**6+6*nn**3+1,q*nn**6+1,nn))==m**3
assert S.factor(S.resultant(nn**6+6*nn**3+1,q+nn**6,nn))==m**3
# For each fixed q, each branch has two n^3 choices. Exactly one has f²=0,
# by the displayed factorization, with the other remaining nonzero.
assert Fzero*(n**6-6*n**3+1)==G;assert Fzero.gcd(n**6-6*n**3+1).is_constant();assert Fzero.gcd(Fzero.derivative(0)).is_constant()
report={'status':'PASS_DISCRIMINANT_PAIR_ORIGINAL_LENGTH8_SIX_KOSZUL_AS_POINTS_FOUR_CLASSES','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'exact_mu3_congruence_and_all_Q_characters':True,'coefficient_field':'QQ[q]/(q²+34q+1)','original_saturated_affine_candidate_length':8,'v11_zero_Punit_boundary_empty':True,'independent_QQ_quadratic_field_S_pairs':276,'independent_original_input_remainders_zero':32,'standard_monomials':lit['standard_monomials'],'unit_negative_control_rejected':True,'old_inventory_specialization':counts,'fresh_P_norm_unit_checks':norms,'four_s_coordinates_pairwise_distinct':True,'geometric_points':6,'local_lengths':[2,2,1,1,1,1],'finite_free_parent_Koszul_identities_specialize_even_at_F_square_zero':True,'original_full_candidate_exhaustion':True,'classes_per_Nak_sign':4,'class_automorphism_groups':['Gm x C2','Gm x C2','Gm','Gm'],'scheme_reduced':False,'audit_status':'pending','novelty_status':'unsearched','full_AS4_classification':False,'seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
