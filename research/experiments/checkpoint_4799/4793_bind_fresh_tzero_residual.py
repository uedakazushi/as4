from pathlib import Path
import json,time,hashlib,struct
from flint import fmpq,fmpq_mpoly
st=time.monotonic();p=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_finite_necessity_exceptions.py');s=p.read_text().split('# y=1/x;')[0];env={'__file__':str(p.resolve()),'__name__':'fresh_tzero_rank_binding'};exec(compile(s,'fresh_tzero_prefix_binding','exec'),env);pc=env['pc'];actual=env['cols'];path=Path('work/4143_tzero_exact_unit_prefix.json.state.txt');lines=iter(path.read_text().splitlines());assert next(lines)=='AS4_QQ_UNIT_STATE 344 3';allkeys=[]
for j in range(347):
 kind,key,n=next(lines).split();assert kind=='COL';key=int(key);allkeys.append(key);d={}
 for i in range(int(n)):
  row,co=next(lines).split('\t',1);d[int(row)]=fmpq_mpoly(co,pc)
 assert d==actual[key],('FRESH_QQ_FULL_RESIDUAL_MISMATCH',key)
assert set(allkeys)==set(actual)
meta=json.load(open('work/4789_tzero_full_residual_ZZ_metadata.json'));assert meta['input_sha256']==hashlib.sha256(path.read_bytes()).hexdigest();binary=Path('work/4789_tzero_full_residual_ZZ.bin');assert meta['output_sha256']==hashlib.sha256(binary.read_bytes()).hexdigest();scales={r['key']:fmpq(r['integer_column_scale']) for r in meta['cleared_column_scales']}
f=binary.open('rb');r32=lambda:struct.unpack('<I',f.read(4))[0];assert [r32() for i in range(4)]==[0x4153344B,0,344,0];termcount=0
for j in range(344):
 key,n=r32(),r32();d={}
 for i in range(n):
  row,nn=struct.unpack('<QI',f.read(12));co={}
  for k in range(nn):
   ex,ln=r32(),r32();a=int(f.read(ln));co[(ex&255,(ex>>8)&255)]=fmpq(a);termcount+=1
  d[row]=pc.from_dict(co)
 assert d=={row:a*scales[key] for row,a in actual[key].items()},('NATIVE_ZZ_COLUMN_MISMATCH',key)
assert not f.read();assert termcount==meta['terms'];report={'status':'PASS_FRESH_ORIGINAL_TZERO_ALL344_RESIDUAL_QQ_COLUMNS_AND_NATIVE_ZZ_BRIDGE','original_source_count':826,'original_targets':3,'exact_constant_pivots':482,'all344_source_and3_target_QQ_residual_columns_equal_saved_state':True,'all1348150_integer_terms_equal_fresh_residual_times_cleared_column_scales':True,'input_source_state_sha256':meta['input_sha256'],'native_binary_sha256':meta['output_sha256'],'fresh_prefix_source_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'seconds':time.monotonic()-st};Path('work/4793_fresh_tzero_residual_binding.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
