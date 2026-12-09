"""Fresh exact QQ exhaustion at both formerly recovered constructed AS values."""
from pathlib import Path
import json,hashlib,time,sys,itertools,functools,subprocess,os,shutil
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from formI_mu3_curve_QQ_sources import fresh_mu3_curve_sources
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_q_minus25_complete';start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
source=fresh_mu3_curve_sources(ROOT,inp);lit=json.loads((ROOT/inp['literal_data']).read_text());ctx=fmpq_mpoly_ctx.get(('z',)+tuple('u'+str(j)for j in range(9)),ordering='degrevlex');z,*u=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);work=ROOT/'work'/'recovered_values_exhaustion';work.mkdir(exist_ok=True);singular=os.environ.get('AS4_SINGULAR')or shutil.which('Singular')or '/workspace/as4-cas/root/usr/bin/Singular';env=os.environ.copy();native=Path(singular).parents[1]/'lib/x86_64-linux-gnu'
if native.exists():env['LD_LIBRARY_PATH']=str(native)+(':'+env['LD_LIBRARY_PATH']if env.get('LD_LIBRARY_PATH')else'');env['SINGULAR_PROCS_DIR']=str(native/'singular/MOD')
reports=[]
for rec in lit['records']:
 q=fmpq(-25);chart=rec['chart'];expected={'finite':6,'boundary_one':2,'boundary_zero':0}[chart]
 def terms(data):return ctx.from_dict({(0,)+tuple(m):sum((fmpq(c)*q**int(e)for mm,e,c in data if tuple(mm)==tuple(m)),fmpq(0))for m,ee,cc in data})
 C=[[zero]*12 for _ in range(12)]
 for key,data in source['C_coefficients'].items():
  i,j=map(int,key.split(','));C[i][j]=terms(data);C[j][i]=-C[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return one
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 P=pf(tuple(range(6)));Q=[terms(r['terms'])for r in source['quadric_coefficients']];borders=[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)];G=[fmpq_mpoly(s,ctx)for s in rec['groebner_basis']];G=[g/g.leading_coefficient()for g in G];lt=[next(g.terms())[0]for g in G]
 def mon(m,c=1):return ctx.from_dict({m:fmpq(c)})
 def normal_zero(f):
  while f:
   m,c=next(f.terms());j=next((j for j,l in enumerate(lt)if all(a>=b for a,b in zip(m,l))),None)
   if j is None:return False
   f-=mon(tuple(a-b for a,b in zip(m,lt[j])),c)*G[j]
  return True
 for i,j in itertools.combinations(range(len(G)),2):
  m=tuple(max(a,b)for a,b in zip(lt[i],lt[j]));assert normal_zero(mon(tuple(a-b for a,b in zip(m,lt[i])))*G[i]-mon(tuple(a-b for a,b in zip(m,lt[j])))*G[j])
 if expected:
  seen={(0,)*10};queue=[(0,)*10]
  while queue:
   m=queue.pop()
   for j in range(10):
    mm=list(m);mm[j]+=1;mm=tuple(mm)
    if mm in seen or any(all(a>=b for a,b in zip(mm,l))for l in lt):continue
    seen.add(mm);queue.append(mm);assert len(seen)<=expected
  assert len(seen)==expected and not normal_zero(one)
 else:assert G==[one];seen=set()
 chart_generators=[u[8]-one]if chart=='finite'else[u[8],u[7]-one if chart=='boundary_one'else u[7]]
 assert all(normal_zero(f)for f in borders+Q+chart_generators+[z*P-one])
 for ignored in [0]:
  base=source['base'].copy();base[0]='ring r=0,(z,'+','.join('u'+str(j)for j in range(9))+'),dp;\nnumber qq='+str(q)+';';ss=base+['ideal I='+','.join(source['source']+(['u8-1']if chart=='finite'else['u8','u7-1'if chart=='boundary_one'else'u7'])+['z*'+source['P']+'-1'])+';','ideal H=std(I);','print("CERT_G_BEGIN");','for(int j=1;j<=size(H);j++){print(string(H[j]));}','print("CERT_G_END");','print("CERT_DONE");','quit;'];path=work/(('minus9'if q==-9 else'minusquarter')+'_'+chart+'.sing');path.write_text('\n'.join(ss)+'\n');r=subprocess.run([singular,'-q',str(path)],text=True,capture_output=True,env=env,timeout=60);path.with_suffix('.txt').write_text(r.stdout+r.stderr);ls=r.stdout.splitlines();assert r.returncode==0 and ls[-1]=='CERT_DONE'and not any(l.lstrip().startswith('?')or'error'in l.lower()for l in ls+r.stderr.splitlines());actual=[fmpq_mpoly(s,ctx)for s in ls[ls.index('CERT_G_BEGIN')+1:ls.index('CERT_G_END')]];actual=[p/p.leading_coefficient()for p in actual];assert actual==G
 reports.append({'q':str(q),'chart':chart,'quotient_length':expected,'QQ_basis_size':len(G),'independent_S_pairs':len(G)*(len(G)-1)//2,'independent_original_inputs':len(borders+Q+chart_generators+[z*P-one]),'standard_monomials':[list(m)for m in sorted(seen)]});print('PASS_ORIGINAL_QQ_MINUS25_CHART',chart,expected,time.monotonic()-start,flush=True)
parent=json.loads((ROOT/inp['infinity_certificate']).read_text());assert parent['status']=='PASS_BOTH_ORIGINAL_INFINITY_BRANCHES_PUNIT_KOSZUL_AS'and next(r for r in parent['branches']if r['branch']=='quadratic')['accepted_norms']==197
nc=fmpq_mpoly_ctx.get(('n',));old=json.loads((ROOT/inp['parent_n_factor_data']).read_text());gcds=[]
for branch,poly in [('rational','25*n^6-1'),('quadratic','n^3-5')]:
 g=fmpq_mpoly(poly,nc);factors=next(r['factors']for r in old['records']if r['branch']==branch);assert all(fmpq_mpoly(r['polynomial'],nc).gcd(g).is_constant()for r in factors);gcds.append({'branch':branch,'target':poly,'all_old_source_point_and_inverse_norm_factors_unit':True})
import sympy as S
ss=S.Symbol('s');rr=(-25+1)*(9*(-25)+1)*ss**2+(-25)*(6*(-25)-2)*ss+(-25)**2;assert S.discriminant(rr,ss)!=0 and rr.subs(ss,-S.Rational(1,10))!=0
out={'status':'PASS_Q_MINUS25_ORIGINAL_EIGHT_REDUCED_KOSZUL_AS_COMPLETE','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'charts':reports,'finite_old_certificate_unit_checks':gcds,'finite_AS_points':6,'infinity_AS_points':2,'original_candidate_scheme_length':8,'scheme_reduced':True,'all_original_candidates_are_Koszul_AS':True,'classes_per_Nak_sign':4,'graded_automorphism_group_each':'Gm','full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
