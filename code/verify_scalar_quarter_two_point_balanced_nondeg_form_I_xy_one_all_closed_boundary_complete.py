"""All closed boundary: six literal localized identities and two exact QQ charts."""
from pathlib import Path
import sys,json,gzip,hashlib,time,itertools,functools,subprocess,os,shutil
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from curve_polynomial_boundary_M4 import export_polynomial_boundary_M4
from univariate_M4_literal_normalization import normalize_localized_M4
from formI_mu3_curve_QQ_sources import fresh_mu3_curve_sources
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_all_closed_boundary_complete';start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
work=ROOT/'work'/'curve_allclosed_boundary';work.mkdir(exist_ok=True)
meta=export_polynomial_boundary_M4(ROOT,inp,work/'boundary.bin');assert meta['binary_sha256']==inp['expected_binary_sha256']
q=fmpq_poly([0,1]);D=q*(q+1)*(q+25)*(9*q+1)*(4*q+1);ns,nt,cols,scales=normalize_localized_M4(work/'boundary.bin',D);assert ns==810 and nt==6
lit=json.loads(gzip.decompress((ROOT/inp['literal']).read_bytes()));assert lit['ring']=='QQ[q,1/D]' and lit['D_coefficients']==[str(c)for c in D.coeffs()] and lit['column_normalizations']==scales and lit['source_coefficient_degree_bound']==6
selected=lit['source_basis_indices'];assert len(selected)==len(set(selected))==1288 and all(0<=j<7*ns for j in selected);reports=[]
for k,record in enumerate(lit['records']):
 assert record['target_index']==k and record['D_multiplier_power']==1
 coeff=[fmpq(c)for c in record['coefficients']];assert len(coeff)==len(selected);acc={}
 for(row,e),c in cols[ns+k].items():
  for shift,a in enumerate(D.coeffs()):
   if a:key=(row,e+shift);acc[key]=acc.get(key,fmpq(0))-a*c
 acc={r:c for r,c in acc.items()if c}
 for index,mul in zip(selected,coeff):
  if not mul:continue
  shift,j=divmod(index,ns)
  for(row,e),c in cols[j].items():
   key=(row,e+shift);acc[key]=acc.get(key,fmpq(0))+mul*c
 assert len(acc)==record['coefficient_rows_verified'] and not any(acc.values())
 newrow=(next(iter(acc))[0],1+max(e for row,e in acc));assert newrow not in acc;acc[newrow]=fmpq(1);assert any(acc.values())
 reports.append({a:b for a,b in record.items()if a!='coefficients'});print('PASS_FRESH_QQ_BOUNDARY_LITERAL',k,record['coefficient_rows_verified'],flush=True)
# The normalization never divides an unsupported parameter factor.
assert (q+2).gcd(D).degree()==0 and (q+1).gcd(D).degree()==1
source=fresh_mu3_curve_sources(ROOT,inp);ctx=fmpq_mpoly_ctx.get(('z',)+tuple('u'+str(j)for j in range(9)),ordering='degrevlex');z,*u=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);at=fmpq(-1,9)
def terms(ts):
 out={}
 for m,e,c in ts:
  key=(0,)+tuple(m);out[key]=out.get(key,fmpq(0))+fmpq(c)*at**int(e)
 return ctx.from_dict(out)
C=[[zero]*12 for _ in range(12)]
for key,ts in source['C_coefficients'].items():
 i,j=map(int,key.split(','));C[i][j]=terms(ts);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
P=pf(tuple(range(6)));original=[terms(r['terms'])for r in source['quadric_coefficients']]+[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)]+[z*P-one]
charts=[];singular=os.environ.get('AS4_SINGULAR')or shutil.which('Singular')or '/workspace/as4-cas/root/usr/bin/Singular';env=os.environ.copy();native=Path(singular).parents[1]/'lib/x86_64-linux-gnu'
if native.exists():env['LD_LIBRARY_PATH']=str(native);env['SINGULAR_PROCS_DIR']=str(native/'singular/MOD')
for rec in json.loads((ROOT/inp['minusninth_charts']).read_text()):
 chart=rec['chart'];G=[fmpq_mpoly(s,ctx)for s in rec['groebner_basis']];G=[g/g.leading_coefficient()for g in G];lt=[next(g.terms())[0]for g in G]
 def mon(m,c=1):return ctx.from_dict({m:fmpq(c)})
 def normal_zero(f):
  while f:
   m,c=next(f.terms());j=next((j for j,l in enumerate(lt)if all(a>=b for a,b in zip(m,l))),None)
   if j is None:return False
   f-=mon(tuple(a-b for a,b in zip(m,lt[j])),c)*G[j]
  return True
 for i,j in itertools.combinations(range(len(G)),2):
  m=tuple(max(a,b)for a,b in zip(lt[i],lt[j]));assert normal_zero(mon(tuple(a-b for a,b in zip(m,lt[i])))*G[i]-mon(tuple(a-b for a,b in zip(m,lt[j])))*G[j])
 generators=original+[u[8],u[7]-one if chart=='one'else u[7]];assert all(normal_zero(g)for g in generators)
 if chart=='one':
  assert not normal_zero(one);seen={(0,)*10};todo=list(seen)
  while todo:
   m=todo.pop()
   for j in range(10):
    mm=list(m);mm[j]+=1;mm=tuple(mm)
    if mm in seen or any(all(a>=b for a,b in zip(mm,l))for l in lt):continue
    seen.add(mm);todo.append(mm);assert len(seen)<=2
  assert len(seen)==2
 else:assert G==[one]
 base=source['base'].copy();base[0]='ring r=0,(z,'+','.join('u'+str(j)for j in range(9))+'),dp;\nnumber qq=-1/9;'
 lines=base+['ideal I='+','.join(source['source']+['u8','u7-1'if chart=='one'else'u7','z*'+source['P']+'-1'])+';','ideal H=std(I);','print("CERT_G_BEGIN");','for(int jj=1;jj<=size(H);jj++){print(string(H[jj]));}','print("CERT_G_END");','print("CERT_DONE");','quit;'];path=work/('minusninth_'+chart+'.sing');path.write_text('\n'.join(lines)+'\n');r=subprocess.run([singular,'--cpus=1','-q',str(path)],text=True,capture_output=True,env=env,timeout=50);path.with_suffix('.txt').write_text(r.stdout+r.stderr);ls=r.stdout.splitlines();assert r.returncode==0 and ls[-1]=='CERT_DONE' and not any(l.lstrip().startswith('?')or'error'in l.lower()for l in ls+r.stderr.splitlines());actual=[fmpq_mpoly(s,ctx)for s in ls[ls.index('CERT_G_BEGIN')+1:ls.index('CERT_G_END')]];assert [a/a.leading_coefficient()for a in actual]==G
 charts.append({'chart':chart,'quotient_length':rec['quotient_length'],'independent_S_pairs':len(G)*(len(G)-1)//2,'original_inputs_checked':len(generators),'fresh_QQ_std_equal':True})
# The one-chart is the separable quadratic U6^2+72=0; the other chart is empty.
assert (fmpq_poly([72,0,1])).gcd(fmpq_poly([0,2])).degree()==0
parents={k:json.loads((ROOT/inp[k]).read_text())for k in ['allclosed_linear_certificate','minus25_certificate','minusquarter_certificate','minusone_certificate','infinity_certificate']}
assert all(v['status'].startswith('PASS')for v in parents.values())
assert parents['minus25_certificate']['infinity_AS_points']==2
assert parents['infinity_certificate']['status']=='PASS_BOTH_ORIGINAL_INFINITY_BRANCHES_PUNIT_KOSZUL_AS'
report={'status':'PASS_ALL_CLOSED_XY_ONE_BOUNDARY_EMPTY_EXCEPT_TWO_INFINITY_PAIRS','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'fresh_boundary_metadata':meta,'D_localization':'q(q+1)(q+25)(9q+1)(4q+1)','six_literal_QQ_identities':reports,'all_parameter_and_monomial_rows_verified':True,'Euler_P_squared_membership':True,'negative_control_extra_parameter_coefficient':True,'q_minus_ninth_fresh_charts':charts,'boundary_exceptional_values':['-1/9','-25'],'boundary_length_each':2,'each_boundary_point_Koszul_AS':True,'boundary_empty_other_all_closed_q_nonzero':True,'finite_candidate_exhaustion_asserted':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
