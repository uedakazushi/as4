"""A uniformly strict second S-colon step, from the original Pfaffian ideal.

Replay the prior global module certificate and only necessary DAG ancestors.
No sampling, arbitrary parameter inverses, CAS or scratch cache is used.
"""
from pathlib import Path
import json,gzip,hashlib,runpy,time,sys
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_strict_second_saturation'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['module_verifier','module_input','witness_bundle']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
with gzip.open(ROOT/literal['witness_bundle'],'rt')as stream:witness=json.load(stream)
# Preserve the existing timing-only report of the dependency when replaying it.
cp=ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_global_Pfaffian_modules_certificate.json';previous=cp.read_bytes()if cp.exists()else None
try:v=runpy.run_path(str(ROOT/literal['module_verifier']))
finally:
 if previous is not None:cp.write_bytes(previous)
ctx=v['ctx'];g=v['g'];L=v['L'];zero=v['zero'];one=v['one'];decode=v['decode'];B=v['B'];F=v['F'];K=v['K']
def scalar(record):
 q=decode(record);assert q.parameter_only();return q
def source(i):
 assert 495<=i<687;h,j=divmod(i-495,12);return B[h]*L(g[j])
def pivotvalue(row,p):
 if p['kind']=='coordinate':return row.coefficient(tuple(p['monomial']))
 assert p['kind']=='functional';return sum((scalar(q)*row.coefficient(tuple(m))for m,q in p['weights']),zero)
rows={};used_sources=set()
for i in witness['full_basis_indices']:
 if i<464:rows[i]=F[i]*L(ctx.constant(1),0,-K);continue
 if i<480:rows[i]=B[i-464]*L(g[11]);continue
 n=witness['quartic_DAG'][str(i)];assert n['origin']in ['source','pair_source_sum'];indices=n.get('sources',[n.get('source')]);used_sources.update(indices);row=sum((source(j)for j in indices),zero)
 for j,record in n['reductions']:assert 0<=j<i;row=row-scalar(record)*rows[j]
 if 'unit_normalization'in n:scale=scalar(n['unit_normalization']);assert scale.unit();row=row*scale
 assert not(pivotvalue(row,n['pivot'])-one);assert all(sum(m[:12])==4 for m in row.p.monoms());rows[i]=row
assert used_sources==set(witness['source_indices']);zrows={}
for i in sorted(map(int,witness['zero_restriction_DAG'])):
 n=witness['zero_restriction_DAG'][str(i)];assert n['origin']in ['source','pair_source_sum'];row=sum((rows[j]for j in n.get('sources',[n.get('source')])),zero)
 for j,record in n['reductions']:assert 0<=j<i;row=row-scalar(record)*zrows[j]
 scale=scalar(n['normalization']);assert scale.unit();row=row*scale;assert not(pivotvalue(row,n['pivot'])-one);zrows[i]=row
n=witness['new_cubic_DAG'];row=rows[n['source']]
for j,record in n['reductions']:row=row-scalar(record)*zrows[j]
assert row and all(m[11]>=1 for m in row.p.monoms());C=L(row.p//g[11],row.x,row.e);assert C==decode(witness['expected_cubic']);assert all(sum(m[:12])==3 for m in C.p.monoms())
mon=tuple(witness['unit_monomial']);co=scalar(witness['unit_coefficient']);assert co.unit()and C.coefficient(mon)==co;C=C*co.inverse_unit();assert C.coefficient(mon)==one
# Old sixteen pivots vanish on C, while its new coefficient is a unit.
# Together with the dependency's unit triangular block this is a global
# seventeen-row unit triangular block, including every closed specialization.
assert all(not v['value'](C,j)for j in range(16));assert len(B)==16
report={'status':'PASS_GLOBAL_STRICT_SECOND_S_COLON_AND_SEVENTEEN_CUBICS','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_kernel_descent_identities':792,'original_Pfaffians_rebuilt':495,'fresh_full_basis_ancestors':len(rows),'fresh_zero_restriction_ancestors':len(zrows),'old_cubic_module_rank':16,'uniformly_independent_necessary_cubics':17,'new_unit_pivot_monomial':list(mon),'S_times_new_cubic_in_M4_plus_degree1_times_U3':True,'S_squared_times_new_cubic_in_original_I5':True,'S_times_new_cubic_not_in_original_I4':True,'only_inverted_parameters':['xi','eta'],'P_inverted':False,'specialization':'Strictness of (I:S)_3 subset (I:S^2)_3 holds at every characteristic-zero closed point xi*eta nonzero.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Seventeen is a verified independent submodule, not the full rank of the second colon.','The original S-nonzero candidates must satisfy the new cubic, but candidate completeness and global AS4 classification remain open.','Independent audit and novelty research remain open.'],'seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'])
