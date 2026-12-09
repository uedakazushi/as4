from pathlib import Path
import json,subprocess
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
e=[0]*21;e[0]=3;e[1]=-1;e[18]=-1
raw=struct.pack('<IIII',0x41533456,21,4,1)
for key,scale,powers,second in [(10,1,[0]*21,k+11),(20,2,e,k+11),(30,1,[0]*21,k+12),(40,None,None,None),(6000,1,[0]*21,k+11)]:
 raw+=struct.pack('<II',key,0 if scale is None else 2)
 if scale is not None:raw+=item(16,k+t,scale,powers)+item(256,second,scale,powers)
base='/tmp/as4-research/8076_proportional_control';gz=base+'.bin.gz';sha=save(gz,raw);zst=base+'.bin.zst'
q=subprocess.run(['zstd','-9','--check','-c'],input=raw,capture_output=True);assert q.returncode==0;Path(zst).write_bytes(q.stdout)
reports=[]
for i,path in enumerate([gz,zst]):
 out=base+'_'+str(i)+'.json';q=subprocess.run(['work/8076_native',path,out,sha],capture_output=True,text=True);assert q.returncode==0,(q.stdout,q.stderr);reports.append(json.load(open(out)))
assert reports[0]==reports[1];r=reports[0];assert r['groups_with_duplicates']==[[10,20]]and r['zero_sources']==1 and r['potential_unit_proportional_redundant_sources']==1
lam=2*k**3/(t*(2*k+1))
for N in [k+t,k+11]:assert S.cancel(2*S.prod(f**x for f,x in zip(SF,e))*N-lam*N)==0
assert S.expand((k+12)-(k+11))!=0
q=subprocess.run(['work/8076_native',zst,base+'_wrong_hash.json','0'*64],capture_output=True,text=True);assert q.returncode!=0
Path('work/8076_proportional_hash_independent_certificate.json').write_text(json.dumps(dict(status='PASS_KNOWN_UNIT_FULL_COLUMN_PROPORTIONAL_HASH_GZIP_ZSTD_IDENTICAL_AND_SYMPY_NORMALIZATION',known_unit_proportional_pair=[10,20],same_leading_numerator_but_changed_other_cell_not_grouped=True,target_identical_column_excluded=True,actual_zero_source_count=1,full_input_RAW_SHA_required=True,unknown_leading_numerator_not_inverted=True,actual_research_source_operation_applied=False),indent=2)+'\n');print('PROPORTIONAL_SOURCE_HASH_CONTROLS_PASS')
