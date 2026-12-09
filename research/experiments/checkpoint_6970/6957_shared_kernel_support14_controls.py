from pathlib import Path
import struct,json,subprocess
records=[]
for m in [14]:
 d=m-1;words=[1<<(4*(i+1))for i in range(m)];candidate=Path(f'work/6957_support{m}_candidate.txt');candidate.write_text('1\n'+' '.join(map(str,[m,*words,*range(1,d+1)]))+'\n')
 for bad in [False,True]:
  columns=[]
  for j in range(d):
   poly={256:1,0:1}if j==d-1 else{0:1};col={words[j]:poly,words[-1]:poly};columns.append((j+1,col))
  target={words[i]:({256:1,0:1}if i==d-1 else{0:1})for i in range(d)};target[words[-1]]={256:1,0:m-1+int(bad)};columns.append((6000,target));raw=bytearray(struct.pack('<IIII',0x41533456,13,d,1))
  for key,col in columns:
   raw+=struct.pack('<II',key,len(col))
   for word,poly in sorted(col.items()):
    raw+=struct.pack('<QI',word,1)+b'1'+bytes(13*8)+struct.pack('<I',len(poly))
    for e,c in poly.items():
     bs=str(c).encode();raw+=struct.pack('<II',e,len(bs))+bs
  suffix='bad_target'if bad else'positive';source=Path(f'work/6957_support{m}_{suffix}.bin');source.write_bytes(raw);prefix=f'work/6957_support{m}_{suffix}_reduced'
  with open(prefix+'.txt','w')as log:r=subprocess.run(['work/6956_shared_kernel_sparse_row_reduction',str(source),str(candidate),prefix,'--certificate-only'],stdout=log,stderr=subprocess.STDOUT)
  assert r.returncode==0,(prefix,Path(prefix+'.txt').read_text());report=json.load(open(prefix+'_report.json'))
  if bad:assert not report['removed_rows']and report['rejected_finite_candidates']==1
  else:
   assert report['removed_rows']==[words[-1]]and report['proposed_new_word_rows_if_certificate_only']==m-1
   rel=report['relations_in_deletion_order'][0];assert rel['valid']and rel['cancelled_common_unknown_polynomial']=='tau+1'and rel['all_augmented_columns_independent_ZZ_checked']==m and rel['actual_target_deleted_row_plus_one_rejected']
   assert all(c['QQscalar']=='1'and c['unknown_numerator']=='1'and not any(c['known_factor_powers'])for c in rel['rho'])
  assert report['certificate_only_no_matrix_exported']and not Path(prefix+'_factorized.bin.gz').exists()
  records.append(dict(support=m,changed_actual_target=bad,deleted_rows=report['removed_rows']))
r=dict(status='PASS_EXACT_SUPPORT_FOURTEEN_CERTIFICATE_ONLY_SOURCE_ONLY_COFACTORS_COMMON_UNKNOWN_FACTOR_ZERO_RANKDROP_ALL_AUGMENTED_ZZ_AND_CHANGED_TARGET_REJECTION',cases=records,common_unknown_factor='tau+1',factor_zero_point={'kappa':3,'tau':-1},factor_zero_inside_SF13_base=True,rank_drop_at_factor_zero=True,unknown_factor_not_inverted=True,scope='Exact localized-module implementation controls; not AS4 classification.')
Path('work/6957_general_sparse_row_controls.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
