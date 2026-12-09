from pathlib import Path
from fractions import Fraction
import json,gzip,hashlib,subprocess,sympy as S
h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[:h.index('cols=[')]);hh=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();ctxns={};exec(hh[:hh.index("prefix='work/7302")],ctxns);decode=ctxns['decode'];K,T=k,t
B1=S.Matrix([k,-k-2,k+5,-k-4]);B2=S.Matrix([0,t-4,-k*k-4*k+6,-k-4]);C={10:S.Matrix([k,2,1,0]),11:S.Matrix([k,3,0,1]),12:S.Matrix([0,t-4,1,1]),14:B1};words=[16,256,4096,65536];selected={10:[256,4096],11:[65536],12:[4096],14:[]};cols=[];expected={}
for key,ws in selected.items():
 v=C[key];first=(v-v[0]/k*B1).applyfunc(S.cancel);l2=S.cancel(first[1]/(t-4));cols.append((key,{w:first[words.index(w)]for w in ws}));expected[key]={w:S.cancel(first[words.index(w)]-l2*B2[words.index(w)])for w in ws if w!=256}
raw=encode(cols,len(cols));path='work/7500_sparse_control_source_cells.bin.gz';Path(path).write_bytes(gzip.compress(raw,mtime=0));sha=hashlib.sha256(raw).hexdigest();R=json.load(open('work/7496_second_prepass_report.json'));B=json.load(open('work/7496_first_projection_report.json'));s2=hashlib.file_digest(gzip.open('work/7496_control_B2.bin.gz','rb'),'sha256').hexdigest();prefix='work/7500_sparse_cell_projection';args=['work/7499_project_saved_source_cells_with_external_multipliers',path,'work/7496_control_B2.bin.gz','work/7496_second_prepass_multipliers.bin.gz','256',prefix,sha,s2,R['multipliers_raw_sha256']]
def run(a,good=True):
 with open(a[5]+'.txt','w')as f:r=subprocess.run(a,stdout=f,stderr=subprocess.STDOUT)
 assert(r.returncode==0)==good,(a[5],r.returncode)
run(args);d=decode(prefix+'_updated_cells.bin.gz');assert set(d)==set(selected)
def expr(a):
 q,e,N=a;return S.Rational(q)*S.sympify(str(N).replace('^','**'),locals={'k':k,'tau':t})*S.prod(f.as_expr()**n for f,n in zip(factors,e))
for key,col in expected.items():
 assert set(d[key])=={w for w,v in col.items()if v!=0}
 for w,v in col.items():assert S.cancel((expr(d[key][w])if w in d[key]else 0)-v)==0
report=json.load(open(prefix+'_source_pools.json'));assert report['all_saved_cell_ZZ_identities']==4 and report['real_nonpivot_plusone_rejections']==1 and report['input_raw_sha256']is None
for row in report['pools']:
 for e in row['entries']:
  value=S.Rational(e['q'])*S.sympify(e['N'].replace('^','**'),locals={'k':k,'tau':t})*S.prod(f.as_expr()**a for f,a in zip(factors,e['known_factor_powers']));assert S.cancel(value-expected[e['source_key']][row['row']])==0
neg=[]
for label,index in [('snapshot_SHA',6),('B_SHA',7),('lambda_SHA',8)]:
 a=list(args);a[5]='work/7500_reject_'+label;a[index]='0'*64;run(a,False);assert not Path(a[5]+'_source_pools.json').exists();neg.append(label)
bad='work/7500_target_role_input.bin.gz';Path(bad).write_bytes(gzip.compress(encode(cols,len(cols)-1),mtime=0));a=list(args);a[1]=bad;a[5]='work/7500_reject_target_role';run(a,False);neg.append('target_roles_refused')
r=dict(status='PASS_SAVED_CELL_PROJECTION_INDEPENDENT_SYMPY_ALL_PRESENT_VALUES_MISSING_CELLS_REMAIN_UNKNOWN_ZERO_SOURCES_RETAINED_SOURCE_ONLY_AND_RAW_HASH_NEGATIVES',saved_cells_checked=4,missing_source_cells_never_generated=True,zero_source_key_retained=True,negative_controls=neg,scope='Sparse cell snapshot control; not a complete source-column transform.');Path('work/7500_saved_source_cell_projection_controls.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
