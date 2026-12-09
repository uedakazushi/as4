from pathlib import Path
import struct,gzip,json,subprocess,hashlib
s1={16:{1:1,0:-2}}
s2={256:{1:1,0:-3},4096:{1:3,0:-9}}
t={16:{1:1,0:-2},256:{1:2,0:-6},4096:{1:6,0:-18}}
p=Path('work/7047_fixed_kappa3_unit_fixture.bin')
with p.open('wb')as f:
 f.write(struct.pack('<IIII',0x4153344B,0,2,1))
 for key,c in [(10,s1),(11,s2),(6000,t)]:
  f.write(struct.pack('<II',key,len(c)))
  for r,d in sorted(c.items()):
   f.write(struct.pack('<QI',r,len(d)))
   for e,z in sorted(d.items(),reverse=True):
    b=str(z).encode();f.write(struct.pack('<II',e,len(b))+b)
for code,prefix,args in [('7045','7047_parallel',[]),('7046','7047_serial',['work/7047_parallel_pivots.txt'])]:
 exe=next(p for p in Path('work').glob(code+'_*prefix')if p.is_file())
 run=subprocess.run([str(exe),str(p),'work/'+prefix,'20']+args,check=True,capture_output=True,text=True);Path('work/'+prefix+'.txt').write_text(run.stdout+run.stderr)
a=gzip.open('work/7047_parallel_residual.bin.gz','rb').read();b=gzip.open('work/7047_serial_residual.bin.gz','rb').read();assert a==b
r=json.load(open('work/7047_parallel_report.json'));sr=json.load(open('work/7047_serial_report.json'));assert r['target_unit_scales']==sr['target_unit_scales'];assert r['unit_pivots']==1 and r['residual_sources']==1 and r['residual_rows']==2
assert r['unit_factors']==['k','k-2','k-4','3*k-16','2*k-3','4*k+3']
# Independently decode. Unknown s-3 is preserved; no illegal pivot or division.
pos=16;got={}
for _ in range(2):
 key,nr=struct.unpack_from('<II',a,pos);pos+=8;c={}
 for _ in range(nr):
  row,nn=struct.unpack_from('<QI',a,pos);pos+=12;d={}
  for _ in range(nn):
   e,n=struct.unpack_from('<II',a,pos);pos+=8;d[e]=int(a[pos:pos+n]);pos+=n
  c[row]=d
 got[key]=c
assert pos==len(a) and got[11]==got[6000]==s2
assert r['target_unit_scales'][0]['QQscalar']=='1/2' and r['target_unit_scales'][0]['factor_powers']==[0]*6
# Forbidden second-variable term must be rejected before any checkpoint.
x=bytearray(p.read_bytes());struct.pack_into('<I',x,36,256);bad=Path('work/7047_bad_second_variable.bin');bad.write_bytes(x)
run=subprocess.run(['work/7045_fixed_kappa3_six_unit_prefix',str(bad),'work/7047_bad','20'],capture_output=True,text=True);assert run.returncode and 'univariate' in run.stderr
out={'status':'PASS_FIXED_KAPPA3_SIX_UNIT_PREFIX_SERIAL_PARALLEL_BYTES_AND_TARGET_SCALES_KNOWN_FACTOR_REMOVAL_UNKNOWN_S_MINUS3_NOT_INVERTED_BAD_SECOND_VARIABLE_REJECTED','raw_sha256':hashlib.sha256(a).hexdigest(),'actual_prefix_report':r,'negative_second_variable_message':run.stderr.strip()}
Path('work/7047_fixed_kappa3_prefix_controls.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'])
