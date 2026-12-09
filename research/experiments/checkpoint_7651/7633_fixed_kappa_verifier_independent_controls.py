from pathlib import Path
import json,gzip,hashlib,subprocess,sympy as S
h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[:h.index('cols=[')]);delta=k*k-k*t+2*k+1;g=(k+1)*t**3/((k-3)**2*(t-4));ells=[{16:S.Integer(-2),256:S.Integer(1)},{16:-2*g,256:g}];base=[(10,{16:(k+t)/(k-3),256:2*(k+t)/(k-3)+(k-5)*(t+1)/((t-2)**2*delta),4096:(k+t)/(k-8)}),(11,{16:(k-5)*(t+2),256:2*(k-5)*(t+2)}),(6000,{16:k*t+1,256:2*(k*t+1)+(k-5)*(k+t)/(delta*t)})];h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);operators=[]
for j,E in enumerate(ells):
 p=f'work/7633_fixed_control_covector{j}.bin.gz';Path(p).write_bytes(gzip.compress(encode([(j,E)],0),mtime=0));C=decode(p)[j];operators.append('2 16\n'+''.join(str(w)+' '+str(q)+' '+str(F).replace(' ','')+' '+' '.join(map(str,e))+'\n'for w,(q,e,F)in sorted(C.items())))
rel='work/7633_fixed_control_relations.txt';Path(rel).write_text('2\n'+''.join(operators));records=[]
for name,K,cols,expected in [('only_k5',5,base,2),('other_k7',7,base,0),('zero_target_k5',5,base[:2]+[(6000,{16:(k-5)*(t+7),256:2*(k-5)*(t+7)})],2)]:
 raw=encode(cols,2);inp=f'work/7633_{name}_input.bin.gz';Path(inp).write_bytes(gzip.compress(raw,mtime=0));prefix=f'work/7633_{name}'
 if K==5:
  for key,C in cols:
   for E in ells:assert S.cancel(sum(E[w]*C.get(w,0)for w in E).subs(k,K))==0
 else:assert S.cancel(sum(ells[0][w]*cols[0][1].get(w,0)for w in ells[0]).subs(k,K))!=0
 with open(prefix+'.txt','w')as f:subprocess.run(['work/7633_fixed_kappa_augmented_row_verifier',inp,rel,prefix,hashlib.sha256(raw).hexdigest(),str(K)],stdout=f,stderr=subprocess.STDOUT,check=True)
 R=json.load(open(prefix+'_report.json'));assert R['specialization_kappa']==K and R['valid_relations']==expected and R['all_input_bytes_hashed_EOF_CRC_verified']
 if K==5:
  for r in R['relations']:assert r['successful_integer_identities']==3 and r['actual_target_plusone_negatives']==1
 else:assert R['counterexample_snapshots'][0]['role']=='source'and R['unparsed_remainder_raw_drained_after_all_invalid']
 records.append(dict(fixture=name,kappa=K,valid=expected,independent_Sympy_rational_identities_or_counter=True,full_original_RAW_hash_and_strict_gzip=True))
raw=encode(base,2);sha=hashlib.sha256(raw).hexdigest();negative=[]
for name,file,K,expected_sha in [('wrong_SHA','work/7633_only_k5_input.bin.gz',5,'0'*64),('vanishing_known_factor','work/7633_only_k5_input.bin.gz',2,sha)]:
 prefix='work/7633_reject_'+name
 with open(prefix+'.txt','w')as f:r=subprocess.run(['work/7633_fixed_kappa_augmented_row_verifier',file,rel,prefix,expected_sha,str(K)],stdout=f,stderr=subprocess.STDOUT)
 assert r.returncode and not Path(prefix+'_report.json').exists();negative.append(name)
for n in [1,8]:
 file=f'work/7633_missing_trailer{n}.bin.gz';Path(file).write_bytes(gzip.compress(raw,mtime=0)[:-n]);prefix=f'work/7633_reject_missing_trailer{n}'
 with open(prefix+'.txt','w')as f:r=subprocess.run(['work/7633_fixed_kappa_augmented_row_verifier',file,rel,prefix,sha,'5'],stdout=f,stderr=subprocess.STDOUT)
 assert r.returncode and not Path(prefix+'_report.json').exists();negative.append('missing_trailer'+str(n))
R=dict(status='PASS_FIXED_KAPPA_VERIFIER_INDEPENDENT_ONLY_K5_IDENTITIES_OTHER_K7_COUNTER_SPECIALIZED_ZERO_SOURCE_AND_TARGET_KNOWN_UNIT_ZERO_WRONG_SHA_TRAILERS',fixtures=records,negative_rejections=negative,scope='Small independent symbolic and role-preserving counter controls only. Full actual fixed-kappa source and target candidate checks pending.');Path('work/7633_fixed_kappa_verifier_independent_control_certificate.json').write_text(json.dumps(R,indent=2)+'\n');print(R['status'],flush=True)
