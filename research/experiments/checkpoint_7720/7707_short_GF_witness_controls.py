from pathlib import Path
import gzip,struct,json,hashlib,subprocess,runpy
verify=runpy.run_path('work/7673_check_fixed_GF_source_witnesses.py')['verify'];SF=[(0,1),(-2,1),(-4,1),(36,-5),(-24,10),(24,26)];cols=[[[1],[]],[[0,1],[-1,1]],[[],[0,-1,1]],[[1],[]],[[],[-1,1]],[[],[-1,1]]];keys=[1,2,3,6000,6001,6002];exe='work/7706_bounded_GF_short_source_witness';records=[];basis=None;basissha=None
for p in[1009,1013]:
 prefix='/tmp/as4-research/7707_short_GF_control_p'+str(p);raw=bytearray(struct.pack('<IIQqIII',0x41533455,2,p,5,2,3,3));raw+=struct.pack('<QQ',16,256)
 for a,b in SF:raw+=struct.pack('<QQ',a%p,b%p)
 for key,C in zip(keys,cols):
  raw+=struct.pack('<I6q',key,0,0,0,0,0,0)
  for F in C:
   raw+=struct.pack('<I',len(F))
   for c in F:raw+=struct.pack('<Q',c%p)
 matrix=prefix+'_matrix.bin.gz';Path(matrix).write_bytes(gzip.compress(raw,mtime=0));sha=hashlib.sha256(raw).hexdigest();args=[exe,matrix,prefix,'3',sha]
 if basis:args +=[basis,basissha]
 q=subprocess.run(args,capture_output=True,text=True);Path('work/7707_control_p'+str(p)+'.txt').write_text(q.stdout+q.stderr);assert q.returncode==0,q.stderr;r=json.load(open(prefix+'_report.json'));assert r['selected_source_variable_basis_size']==7;checked=verify(matrix,prefix+'_witness.bin.gz');assert checked['identities']==6;records.append(checked)
 if basis is None:basis=prefix+'_basis.bin.gz';basissha=r['basis_selection_raw_sha256']
 else:assert r['selected_basis_reused']
# The second run reuses first-prime selection and still independently verifies the source identity.
changed=bytearray(gzip.open(prefix+'_witness.bin.gz','rb').read());at=36
for _ in range(2):n=struct.unpack('<I',changed[at:at+4])[0];at+=4+n
at+=6*4+6*16;mutated=False
for t in range(3):
 at+=4
 for j in range(3):
  at+=48;n=struct.unpack('<I',changed[at:at+4])[0];at+=4
  if n and not mutated:
   value=struct.unpack('<Q',changed[at:at+8])[0];changed[at:at+8]=struct.pack('<Q',(value+1)%p);mutated=True
  at+=8*n
assert mutated
path=prefix+'_changed_witness.gz';Path(path).write_bytes(gzip.compress(changed,mtime=0));rejected=False
try:verify(matrix,path)
except AssertionError:rejected=True
assert rejected
r={'status':'PASS_BOUNDED_GF_SOURCE_WITNESS_EXTRACTION_AND_CROSS_PRIME_FIXED_BASIS_INDEPENDENT_CONTROLS','two_primes':records,'selected_basis_size':7,'actual_witness_coefficient_change_rejected':True,'scope':'Independent toy source identities only; actual short coefficients and all characteristic-zero membership remain pending.'};Path('work/7707_short_GF_witness_control_certificate.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],flush=True)
