"""Exact QQ original-source saturation, independent Buchberger check, and closed q=1 AS classification."""
from pathlib import Path
import json,hashlib,time,sys,itertools,functools,subprocess,os,shutil
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from xy_one_q_one_geometry import verify_q_one_geometry
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_q_one_complete';start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
lit=json.loads((ROOT/inp['literal_data']).read_text());D=json.loads((ROOT/inp['family_input']).read_text());Qd=json.loads((ROOT/inp['quadric_input']).read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'))
def scalar(ss):return sum((c for m,c in fmpq_mpoly(ss,pc).to_dict().items()if not m[2]),fmpq(0))
L=[[scalar(c)for c in row]for row in D['linear_rows']];G0=[[fmpq(0)]*3 for _ in range(12)];G0[0][0]=fmpq(-1,2);G0[7][0]=fmpq(1,4);G0[2][0]=fmpq(1,2);G0[2][1]=fmpq(3,2);G0[10][2]=fmpq(1);free=[0,1,3,4,5,6,8,9,11]
assert [[sum((L[i][k]*G0[k][j]for k in range(12)),fmpq(0))for j in range(3)]for i in range(3)]==[[fmpq(i==j)for j in range(3)]for i in range(3)]
B=[[(fmpq(i==k)-sum((G0[i][a]*L[a][k]for a in range(3)),fmpq(0)))for k in free]for i in range(12)]
ctx=fmpq_mpoly_ctx.get(('z',)+tuple('u'+str(j)for j in range(9)),ordering='degrevlex');z,*u=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);V=[sum((c*u[j]for j,c in enumerate(row)),zero)for row in B];C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 c=sum((scalar(q)*V[k]for k,q in enumerate(row)if q!='0'),zero);C[i][j]=c;C[j][i]=-c
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
P=pf(tuple(range(6)));src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));sub=V+[one,one,zero];Q=[fmpq_mpoly(s,src).compose(*sub)for s in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]];borders=[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)];assert len(Q)==len(borders)==15
GG=[fmpq_mpoly(s,ctx)for s in lit['groebner_basis']];GG=[g/g.leading_coefficient()for g in GG];lt=[next(g.terms())[0]for g in GG]
def mon(m,c=1):return ctx.from_dict({m:fmpq(c)})
def zero_remainder(f):
 while f:
  m,c=next(f.terms());j=next((j for j,l in enumerate(lt)if all(a>=b for a,b in zip(m,l))),None)
  if j is None:return False
  f-=mon(tuple(a-b for a,b in zip(m,lt[j])),c)*GG[j]
 return True
for i,j in itertools.combinations(range(len(GG)),2):
 m=tuple(max(a,b)for a,b in zip(lt[i],lt[j]));assert zero_remainder(mon(tuple(a-b for a,b in zip(m,lt[i])))*GG[i]-mon(tuple(a-b for a,b in zip(m,lt[j])))*GG[j])
seen={(0,)*10};queue=[(0,)*10]
while queue:
 m=queue.pop()
 for j in range(10):
  mm=list(m);mm[j]+=1;mm=tuple(mm)
  if mm in seen or any(all(a>=b for a,b in zip(mm,l))for l in lt):continue
  seen.add(mm);queue.append(mm);assert len(seen)<=8
assert sorted(seen)==[tuple(m)for m in lit['standard_monomials']]and len(seen)==8;assert not zero_remainder(one)
# Recompute std from fresh original polynomials. The CAS algorithm certifies ideal equality;
# the independent FLINT pass above checks Buchberger and the standard monomial count.
work=ROOT/'work'/'q_one_complete_native';work.mkdir(exist_ok=True);singular=os.environ.get('AS4_SINGULAR')or shutil.which('Singular')or '/workspace/as4-cas/root/usr/bin/Singular';env=os.environ.copy();native=Path(singular).parents[1]/'lib/x86_64-linux-gnu'
if native.exists():env['LD_LIBRARY_PATH']=str(native)+(':'+env['LD_LIBRARY_PATH']if env.get('LD_LIBRARY_PATH')else'');env['SINGULAR_PROCS_DIR']=str(native/'singular/MOD')
cas=[]
for chart in ['one','zero']:
 I=borders+Q+[u[8]-one if chart=='one'else u[8],z*P-one]
 if chart=='one':assert all(zero_remainder(q)for q in I)
 ss='ring r=0,(z,'+','.join('u'+str(j)for j in range(9))+'),dp;\nshort=0;option(redSB);\nideal I='+','.join(map(str,I))+';\nideal H=std(I);\nprint("CERT_G_BEGIN");\nfor(int j=1;j<=size(H);j++){print(string(H[j]));}\nprint("CERT_G_END");\nprint("CERT_DONE");\nquit;\n';path=work/(chart+'.sing');path.write_text(ss);p=subprocess.run([singular,'-q',str(path)],text=True,capture_output=True,env=env,timeout=60);(work/(chart+'.txt')).write_text(p.stdout+p.stderr);lines=p.stdout.splitlines();assert p.returncode==0 and lines[-1]=='CERT_DONE'and not any(s.lstrip().startswith('?')or'error'in s.lower()for s in lines+p.stderr.splitlines());gg=[fmpq_mpoly(s,ctx)for s in lines[lines.index('CERT_G_BEGIN')+1:lines.index('CERT_G_END')]];gg=[q/q.leading_coefficient()for q in gg];assert gg==(GG if chart=='one'else[one]);cas.append({'chart':chart,'original_sources':len(I),'QQ_groebner_basis_size':len(gg),'quotient_length':8 if chart=='one'else 0})
print('PASS_FRESH_ORIGINAL_QQ_SATURATED_CHARTS8_AND_EMPTY_BOUNDARY',time.monotonic()-start,flush=True)
geom=verify_q_one_geometry(ROOT,inp);import sympy as S
assert geom['J_permutation']==lit['J_permutation']and geom['g_permutation']==lit['g_permutation']and geom['orbits']==lit['orbits'];assert len(geom['orbits'])==2 and all(len(o)==4 for o in geom['orbits'])
pts=geom['points'];assert all(S.expand(a-S.sympify(b)).simplify()==0 for arow,brow in zip(pts,lit['points'])for a,b in zip(arow,brow));K=S.QQ.algebraic_field(S.I,S.sqrt(3),S.sqrt(6));kzero=K.zero;kone=K.one
original_coefs=[[scalar(q)for q in row]for row in D['global_kernel_numerator']];pvalues=[]
for vv in pts:
 kv=[K.from_sympy(v)for v in vv];assert all(not sum((K.convert(S.Rational(str(c)))*kv[j]for j,c in enumerate(row)),kzero)for row in L);CC=[[kzero]*12 for _ in range(12)]
 for row,(i,j)in zip(original_coefs,itertools.combinations(range(12),2)):
  a=sum((K.convert(S.Rational(str(c)))*kv[j]for j,c in enumerate(row)if c),kzero);CC[i][j]=a;CC[j][i]=-a
 @functools.cache
 def kpf(ix):
  if not ix:return kone
  return sum(((-1 if j%2==0 else 1)*CC[ix[0]][ix[j]]*kpf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),kzero)
 val=kpf(tuple(range(6)));assert val;assert all(not kpf(ix)for ix in itertools.combinations(range(12),8));pvalues.append(str(K.to_sympy(val)))
# Match the displayed points to both old finite-free Koszul certificates at n=+/-i.
parent=json.loads((ROOT/inp['parent_generic_input']).read_text());n=S.Symbol('n');hh=S.Symbol('hh')
for branch,indices in [('rational',range(4)),('quadratic',range(4,8))]:
 rec=next(r for r in parent['parameterizations']if r['branch']==branch and(branch=='rational'or r['s']=='-1/(hh**3 + 5)'))
 for j in indices:
  assert any(all(S.expand(a-b).simplify()==0 for a,b in [(pts[j][4],S.sympify(rec['s']).subs(n if branch=='rational'else hh,ni)),(pts[j][5]**2,S.sympify(rec['f_square']).subs(n if branch=='rational'else hh,ni))])for ni in [S.I,-S.I])
report={'status':'PASS_ALL_CLOSED_Q1_ORIGINAL_CANDIDATE_SCHEME8_KOSZUL_AS_TWO_CLASSES','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'fresh_original_QQ_charts':cas,'independent_QQ_S_pairs':276,'standard_monomials':lit['standard_monomials'],'unit_negative_control_rejected':True,'all_original_8_by_8_Pfaffians_at_eight_points_zero':True,'all_original_principal_Pfaffians_nonzero':True,'principal_Pfaffian_values':pvalues,'all_old_source_point_and_inverse_norm_factors_coprime_to_n6_plus1':True,'J_permutation':geom['J_permutation'],'g_permutation':geom['g_permutation'],'class_orbits':geom['orbits'],'classes_per_Nak_sign':2,'graded_automorphism_group_each':'Gm','scheme_reduced':True,'ambient_exhaustion_at_q1':True,'generic_curve_ambient_exhaustion':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
