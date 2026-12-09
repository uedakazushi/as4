from pathlib import Path
import importlib.util,struct,json
spec=importlib.util.spec_from_file_location('check','work/4184_verify_global_residual_witness.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
# Three rows, only two in the reconstruction minor. The negative control corrupts
# exclusively the extra row, so minor verification alone would miss the error.
S=1;Q=1<<8;U=1<<16
cols=[{10:{S:1},12:{S:2}},{10:{0:1},11:{Q:1},12:{0:2}},{10:{U:1},11:{Q:1},12:{U:2}},{10:{S:1},12:{S:2}}]
def write(path,corrupt=False):
 with Path(path).open('wb')as f:
  f.write(struct.pack('<IIII',0x41533447,2,3,2));f.write(struct.pack('<IIII',0,1,2,3));f.write(struct.pack('<QQ',10,11))
  for j,col in enumerate(cols):
   f.write(struct.pack('<I',len(col)))
   for row,terms in col.items():
    dd=dict(terms)
    if corrupt and j==2 and row==12:dd[0]=1
    f.write(struct.pack('<QI',row,len(dd)))
    for ex,co in dd.items():
     b=str(co).encode();f.write(struct.pack('<II',ex,len(b)));f.write(b)
Path('work/4185_control_proposal.txt').write_text('(u-1)/(s);\n1;\n1;\n0;\n')
write('work/4185_positive.bin');r=m.verify('work/4185_positive.bin','work/4185_control_proposal.txt','work/4185_positive');assert len(r['records'])==2 and all(v['all_rows_checked']==3 for v in r['records'])
write('work/4185_negative.bin',True)
try:m.verify('work/4185_negative.bin','work/4185_control_proposal.txt','work/4185_negative')
except AssertionError as e:
 assert 'IDENTITY_REJECTED rows=[12]'in str(e);msg=str(e)
else:raise AssertionError('corrupted nonminor row incorrectly accepted')
Path('work/4185_global_verifier_controls.json').write_text(json.dumps({'status':'PASS_POSITIVE_AND_NEGATIVE_NONMINOR_ROW_CONTROL','positive_targets':2,'all_rows_per_target':3,'minor_rows':2,'negative_rejection':msg},indent=2)+'\n');print('PASS_POSITIVE_AND_NEGATIVE_NONMINOR_ROW_CONTROL')
