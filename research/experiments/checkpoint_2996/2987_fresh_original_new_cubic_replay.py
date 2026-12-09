from pathlib import Path
import sys,json,gzip,pickle,runpy,time
sys.path.insert(0,'work');sys.path.insert(0,'code')
from importlib import import_module
codec=import_module('2977_native_polynomial_binary')
start=time.monotonic();script=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_global_Pfaffian_modules.py');certificate=Path('certificates/scalar_quarter_two_point_balanced_nondeg_form_II_global_Pfaffian_modules_certificate.json');oldcert=certificate.read_bytes()
try:v=runpy.run_path(str(script))
finally:certificate.write_bytes(oldcert)
ctx=v['ctx'];g=v['g'];L=v['L'];zero=v['zero'];one=v['one'];decode=v['decode'];B=v['B'];F=v['F'];K=v['K'];D=json.loads(Path('work/2983_iterated_cubic_extraction.json').read_text());Q=json.loads(Path('work/2972_functional_quartic_module.json').read_text());seen=set();zseen=set();leaves=set()
def need(i):
 if i in seen:return
 seen.add(i)
 if i<480:return
 n=Q['basis_DAG'][i]
 for j in n.get('sources',[n.get('source')]):leaves.add(j)
 for j,c in n['reductions']:need(j)
def zneed(i):
 if i in zseen:return
 zseen.add(i);n=D['zero_basis_DAG'][i]
 for j in n.get('sources',[n.get('source')]):need(j)
 for j,c in n['reductions']:zneed(j)
for n in D['cubic_DAG']:
 need(n['source'])
 for j,c in n['reductions']:zneed(j)
assert all(495<=i<687 for i in leaves)
def source(i):
 h,j=divmod(i-495,12);return B[h]*L(g[j])
def pivotvalue(row,p):
 if p['kind']=='coordinate':return row.coefficient(tuple(p['monomial']))
 return sum((decode(q)*row.coefficient(tuple(m))for m,q in p['weights']),zero)
rows={}
for i in sorted(seen):
 if i<464:rows[i]=F[i]*L(ctx.constant(1),0,-K);continue
 if i<480:rows[i]=B[i-464]*L(g[11]);continue
 n=Q['basis_DAG'][i];row=sum((source(j)for j in n.get('sources',[n.get('source')])),zero)
 for j,q in n['reductions']:assert j<i;co=decode(q);assert co.parameter_only();row=row-co*rows[j]
 if 'unit_normalization'in n:scale=decode(n['unit_normalization']);assert scale.unit();row=row*scale
 assert not(pivotvalue(row,n['pivot'])-one);rows[i]=row
print('ALL_NEEDED_NONZERO_QUARTIC_DAG_ROWS_FRESH_PASS',len(rows),time.monotonic()-start,flush=True)
zrows={}
for i in sorted(zseen):
 n=D['zero_basis_DAG'][i];row=sum((rows[j]for j in n.get('sources',[n.get('source')])),zero)
 for j,q in n['reductions']:assert j<i;co=decode(q);assert co.parameter_only();row=row-co*zrows[j]
 scale=decode(n['normalization']);assert scale.unit();row=row*scale;assert not(pivotvalue(row,n['pivot'])-one);zrows[i]=row
with gzip.open('work/2983_iterated_cubic.binary.gz','rb')as stream:
 hdr=pickle.load(stream);expected=[codec.read_element(stream,v['space'])for i in range(hdr['new_cubic_count'])];footer=pickle.load(stream);assert footer['roundtrips_exact']
answers=[]
for index,n in enumerate(D['cubic_DAG']):
 row=rows[n['source']]
 for j,q in n['reductions']:co=decode(q);assert co.parameter_only();row=row-co*zrows[j]
 assert row and all(m[11]>0 for m in row.p.monoms());cubic=L(row.p//g[11],row.x,row.e);assert cubic==expected[index];r=cubic
 for j in range(16):
  co=v['value'](r,j)
  if co:r=r-co*B[j]
 assert r
 common=None
 for c in r.groups().values():
  common=c.p if common is None else common.gcd(c.p)
  if common.total_degree()==0:break
 answers.append({'new_cubic':cubic.encode(),'modulo_old16':r.encode(),'parameter_content':str(common),'terms':len(cubic.p),'residual_terms':len(r.p)})
report={'status':'PASS_FRESH_ORIGINAL_GLOBAL_ADDITIONAL_CUBIC_NECESSITY','scope':'Original xi*eta*S units. Fresh614 replay, original quartic DAG and zero-restriction DAG. No P inverse, no extra parameter exclusions.','new_cubics':len(answers),'original_basis_ancestors':len(rows),'zero_basis_ancestors':len(zrows),'source700_leaves':sorted(leaves),'extra_quartic_dependencies':False,'results':answers,'seconds':time.monotonic()-start}
Path('work/2987_fresh_original_new_cubic_replay.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],len(answers),[(a['terms'],a['residual_terms'],a['parameter_content'])for a in answers],report['seconds'],flush=True)
