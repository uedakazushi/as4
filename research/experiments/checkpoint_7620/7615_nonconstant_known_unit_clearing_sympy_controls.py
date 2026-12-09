from pathlib import Path
import json,gzip,hashlib,subprocess,struct,sympy as S
h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[:h.index('cols=[')]);delta=k*k-k*t+2*k+1;ell={16:(k+t)/(k*(t-2)),256:1/(3*(t-4)),4096:-(k+1)/(5*delta)};ell2={w:S.cancel(F*t**3/(k-3)**2)for w,F in ell.items()}

def column(F,G):return{16:S.cancel(ell[256]*F+ell[4096]*G),256:S.cancel(-ell[16]*F),4096:S.cancel(-ell[16]*G),65536:(k+t)**2/((k-3)**7*t**2)}
base=[(10,column(k*k+t,k-3)),(11,column(3*k*t+7,t+2)),(6000,column(k*t+5,k+9))];badell=dict(ell);badell[16]+=1
# Literal operators are encoded by independent Sympy rational-function factoring,
# then decoded by the native coefficient format without numerical sampling.
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);operators=[]
for j,E in enumerate([ell,ell2,badell]):
 file=f'work/7615_nonconstant_covector{j}.bin.gz';Path(file).write_bytes(gzip.compress(encode([(j,E)],0),mtime=0));col=decode(file)[j];lines=['3 16']
 for w,(q,e,F)in sorted(col.items()):lines.append(str(w)+' '+str(q)+' '+str(F).replace(' ','')+' '+' '.join(map(str,e)))
 operators.append('\n'.join(lines)+'\n')
records=[]
for name,cols,rels,expected,role in [('complex_valid',base,operators[:2],2,None),('complex_mixed',base,operators,2,'source'),('complex_target_counter',base[:2]+[(6000,{**base[2][1],16:base[2][1][16]+1})],operators[:2],0,'target'),('complex_zero_target',base[:2]+[(6000,{})],operators[:2],2,None)]:
 for key,C in cols:
  if name not in ['complex_target_counter']:
   for E in [ell,ell2]:assert S.cancel(sum(E[w]*C.get(w,0)for w in E))==0
 raw=encode(cols,2);inp=f'work/7615_{name}_input.bin.gz';Path(inp).write_bytes(gzip.compress(raw,mtime=0));rf=f'work/7615_{name}_relations.txt';Path(rf).write_text(str(len(rels))+'\n'+''.join(rels));compare=[]
 for method,exe in [('old','work/7408_parallel_augmented_row_verifier'),('new','work/7614_two_sided_integer_cleared_row_verifier')]:
  prefix=f'work/7615_{name}_{method}'
  with open(prefix+'.txt','w')as f:subprocess.run([exe,inp,rf,prefix,hashlib.sha256(raw).hexdigest()],stdout=f,stderr=subprocess.STDOUT,check=True)
  R=json.load(open(prefix+'_report.json'));assert R['valid_relations']==expected and R['all_input_bytes_hashed_EOF_CRC_verified']
  if role:assert R['counterexample_snapshots'][0]['role']==role and len(R['counterexample_snapshots'])==1
  for r in R['relations']:
   if r['valid']:assert r['successful_integer_identities']==3 and r['actual_target_plusone_negatives']==1
  compare.append([(r['valid'],r['successful_integer_identities'],r['actual_target_plusone_negatives'])for r in R['relations']])
 assert compare[0]==compare[1];records.append(dict(fixture=name,valid=expected,counter_role=role,all_old_new_per_relation_counters_equal=True,independent_Sympy_global_zero_identities_checked=name!='complex_target_counter'))
for n in [1,8]:
 raw=Path('work/7615_complex_valid_input.bin.gz').read_bytes();file=f'work/7615_complex_missing_trailer{n}.bin.gz';Path(file).write_bytes(raw[:-n]);prefix=f'work/7615_complex_reject_trailer{n}'
 with open(prefix+'.txt','w')as f:R=subprocess.run(['work/7614_two_sided_integer_cleared_row_verifier',file,'work/7615_complex_valid_relations.txt',prefix,'0'*64],stdout=f,stderr=subprocess.STDOUT)
 assert R.returncode!=0 and not Path(prefix+'_report.json').exists()
Path('work/7615_nonconstant_two_sided_clearing_independent_controls.json').write_text(json.dumps(dict(status='PASS_NONCONSTANT_QQ_SF_COVECTORS_NEGATIVE_EXPONENTS_EXTRA_UNUSED_ROWS_MIXED_COUNTERS_ZERO_TARGET_AND_STRICT_TRAILER_CONTROLS',fixtures=records,scope='Independent symbolic fixtures and differential old/new arithmetic only. No full actual634source verification by the new engine yet.'),indent=2)+'\n');print('PASS_COMPLEX_TWO_SIDED_CLEARING_CONTROLS',flush=True)
