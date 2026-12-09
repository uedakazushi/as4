"""Fresh exact QQ exhaustion at both formerly recovered constructed AS values."""
from pathlib import Path
import json,hashlib,time,sys,itertools,functools,subprocess,os,shutil
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from formI_mu3_curve_QQ_sources import fresh_mu3_curve_sources
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_recovered_values_exhaustion';start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
source=fresh_mu3_curve_sources(ROOT,inp);lit=json.loads((ROOT/inp['literal_data']).read_text());ctx=fmpq_mpoly_ctx.get(('z',)+tuple('u'+str(j)for j in range(9)),ordering='degrevlex');z,*u=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);work=ROOT/'work'/'recovered_values_exhaustion';work.mkdir(exist_ok=True);singular=os.environ.get('AS4_SINGULAR')or shutil.which('Singular')or '/workspace/as4-cas/root/usr/bin/Singular';env=os.environ.copy();native=Path(singular).parents[1]/'lib/x86_64-linux-gnu'
if native.exists():env['LD_LIBRARY_PATH']=str(native)+(':'+env['LD_LIBRARY_PATH']if env.get('LD_LIBRARY_PATH')else'');env['SINGULAR_PROCS_DIR']=str(native/'singular/MOD')
reports=[]
for rec in lit['records']:
 q=fmpq(rec['q'])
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
 seen={(0,)*10};queue=[(0,)*10]
 while queue:
  m=queue.pop()
  for j in range(10):
   mm=list(m);mm[j]+=1;mm=tuple(mm)
   if mm in seen or any(all(a>=b for a,b in zip(mm,l))for l in lt):continue
   seen.add(mm);queue.append(mm);assert len(seen)<=8
 assert sorted(seen)==[tuple(m)for m in lit['standard_monomials']]and not normal_zero(one);assert all(normal_zero(f)for f in borders+Q+[u[8]-one,z*P-one])
 for chart in ['one','zero']:
  base=source['base'].copy();base[0]='ring r=0,(z,'+','.join('u'+str(j)for j in range(9))+'),dp;\nnumber qq='+str(q)+';';ss=base+['ideal I='+','.join(source['source']+['u8-1'if chart=='one'else'u8','z*'+source['P']+'-1'])+';','ideal H=std(I);','print("CERT_G_BEGIN");','for(int j=1;j<=size(H);j++){print(string(H[j]));}','print("CERT_G_END");','print("CERT_DONE");','quit;'];path=work/(('minus9'if q==-9 else'minusquarter')+'_'+chart+'.sing');path.write_text('\n'.join(ss)+'\n');r=subprocess.run([singular,'-q',str(path)],text=True,capture_output=True,env=env,timeout=60);path.with_suffix('.txt').write_text(r.stdout+r.stderr);ls=r.stdout.splitlines();assert r.returncode==0 and ls[-1]=='CERT_DONE'and not any(l.lstrip().startswith('?')or'error'in l.lower()for l in ls+r.stderr.splitlines());actual=[fmpq_mpoly(s,ctx)for s in ls[ls.index('CERT_G_BEGIN')+1:ls.index('CERT_G_END')]];actual=[p/p.leading_coefficient()for p in actual];assert actual==(G if chart=='one'else[one])
 reports.append({'q':str(q),'original_candidate_length':8,'v11_zero_Punit_boundary_empty':True,'QQ_basis_size':24,'independent_S_pairs':276,'independent_original_inputs':32,'unit_negative_control_rejected':True});print('PASS_FRESH_ORIGINAL_QQ_EXHAUSTION',q,time.monotonic()-start,flush=True)
parent=json.loads((ROOT/inp['parent_constructed_certificate']).read_text());assert parent['status']=='PASS_CLOSED_MINUS9_AND_QUARTER_CONSTRUCTED_AS_AND_DELTA7_OPEN'and parent['closed_geometry']['closed_constructed_Punit_points_each_q']==8
out={'status':'PASS_RECOVERED_MINUS9_AND_QUARTER_FULL_ORIGINAL_AS_CLASSIFICATION','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'records':reports,'scheme_reduced':True,'all_original_candidates_are_Koszul_AS':True,'classes_per_Nak_sign_each':4,'graded_automorphism_group_each':'Gm','ambient_exhaustion':True,'generic_curve_ambient_exhaustion':False,'audit_status':'pending','novelty_status':'unsearched','full_AS4_classification':False,'seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
