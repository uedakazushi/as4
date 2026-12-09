from pathlib import Path
from fractions import Fraction
import json,gzip,hashlib,subprocess,sympy as S
h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[:h.index('cols=[')]);hh=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();ctxns={};exec(hh[:hh.index("prefix='work/7302")],ctxns);decode=ctxns['decode'];words=[16,256,4096,65536];C=[S.Matrix(v)for v in [(k,2,1,0),(k,3,0,1),(0,t-4,1,1),(0,t-4,k,2)]];a1=[k+5,-k-4,0,0];a2=[0,0,k+6,-k-5];B1=sum((a*v for a,v in zip(a1,C)),S.zeros(4,1)).applyfunc(S.expand);B2=sum((a*v for a,v in zip(a2,C)),S.zeros(4,1)).applyfunc(S.expand);C+=[B1,S.zeros(4,1)];T=(C[2]+(k+5)*B1+(t+1)*B2).applyfunc(S.expand);keys=[10,11,12,13,14,15,6000,6001];values=C+[T,S.zeros(4,1)]
def col(v):return{w:x for w,x in zip(words,v)if x!=0}
def write(path,raw):Path(path).write_bytes(gzip.compress(raw,compresslevel=1,mtime=0));return hashlib.sha256(raw).hexdigest()
def run(args,path,good=True):
 with open(path,'w')as f:r=subprocess.run(args,stdout=f,stderr=subprocess.STDOUT)
 assert(r.returncode==0)==good,(path,r.returncode)
parent='work/7496_control_parent.bin.gz';b1='work/7496_control_B1.bin.gz';b2='work/7496_control_B2.bin.gz';ps=write(parent,encode(list(zip(keys,map(col,values))),6));s1=write(b1,encode([(4000000000,col(B1))],1));s2=write(b2,encode([(4000000000,col(B2))],1));pre='work/7496_first_projection';run(['work/7449_stream_redundant_known_unit_source_projection',parent,b1,'16',pre,ps,s1],pre+'.txt');F=json.load(open(pre+'_report.json'));prefix='work/7496_second_prepass';args=['work/7494_precompute_second_triangular_pivot_multipliers',parent,b2,'256',prefix,ps,s2,b1,'16',s1,pre+'_multipliers.bin.gz',F['multipliers_raw_sha256']];run(args,prefix+'.txt');R=json.load(open(prefix+'_report.json'));got=decode(prefix+'_multipliers.bin.gz');assert set(got)==set(keys)
def expr(a):
 q,e,N=a;return S.Rational(q)*S.sympify(str(N).replace('^','**'),locals={'k':k,'tau':t})*S.prod(f.as_expr()**n for f,n in zip(factors,e))
for key,v in zip(keys,values):
 want=S.cancel((v[1]-v[0]/k*B1[1])/(t-4));actual=expr(got[key][256])if got[key]else 0;assert S.cancel(actual-want)==0
assert R['all_multiplier_ZZ_identities']==8 and R['actual_target_multiplier_plusone_rejections']==2
negative=[]
for label,index,bad in [('wrong_parent_SHA',5,'0'*64),('wrong_B2_SHA',6,'0'*64),('wrong_B1_SHA',9,'0'*64),('wrong_first_lambda_SHA',11,'0'*64)]:
 a=list(args);a[4]='work/7496_reject_'+label;a[index]=bad;run(a,a[4]+'.txt',False);assert not Path(a[4]+'_report.json').exists();negative.append(label)
for count in [1,8]:
 for label,index in [('parent',1),('first_lambda',10)]:
  path=f'work/7496_missing_{label}_{count}.bin.gz';Path(path).write_bytes(Path(args[index]).read_bytes()[:-count]);a=list(args);a[4]=f'work/7496_reject_{label}_trailer{count}';a[index]=path;run(a,a[4]+'.txt',False);assert not Path(a[4]+'_report.json').exists();negative.append(f'{label}_missing_trailer{count}')
badcol=col(B2);badcol[16]=S.Integer(1);path='work/7496_nontriangular_B2.bin.gz';sha=write(path,encode([(4000000000,badcol)],1));a=list(args);a[2]=path;a[6]=sha;a[4]='work/7496_reject_nontriangular';run(a,a[4]+'.txt',False);negative.append('B2_first_pivot_nonzero_refused')
badcol=col(B2);badcol[256]=k+5;path='work/7496_nonunit_B2.bin.gz';sha=write(path,encode([(4000000000,badcol)],1));a=list(args);a[2]=path;a[6]=sha;a[4]='work/7496_reject_nonunit_pivot';run(a,a[4]+'.txt',False);negative.append('unknown_nonunit_second_pivot_refused')
r=dict(status='PASS_INDEPENDENT_SYMPY_ALL_SECOND_TRIANGULAR_MULTIPLIERS_BOTH_NONUNIT_SOURCE_COMBINATIONS_ZERO_SOURCES_TARGETS_AND_STRICT_SHA_TRAILER_PIVOT_NEGATIVES',actual_multiplier_identities=8,target_plusone_negatives=2,negative_controls=negative,full_physical_parent_SHA=True,scope='Small exact controls for second-block prepass only. Actual634+3 prepass still required.');Path('work/7496_second_triangular_multiplier_controls.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
