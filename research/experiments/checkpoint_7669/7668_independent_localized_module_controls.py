from pathlib import Path
import struct,gzip,hashlib,subprocess,json,time
P=1009
SF=[(0,1),(-2,1),(-4,1),(36,-5),(-24,10),(24,26)]
# Independently prescribed exact column module: x is invertible, x-1 is not.
sources=[[[0,-1,1],[]],[[-2,1],[-1,1]],[[],[0,-1,1]]]
targets=[[[1],[]],[[],[-1,1]],[[],[1]]]
raw=bytearray(struct.pack('<IIQqIII',0x41533455,2,P,5,2,3,3))
raw+=struct.pack('<QQ',16,256)
for a,b in SF:raw+=struct.pack('<QQ',a%P,b%P)
for j,col in enumerate(sources+targets):
 raw+=struct.pack('<I6q',j+1,0,0,0,0,0,0)
 for coefficients in col:
  raw+=struct.pack('<I',len(coefficients))
  for c in coefficients:raw+=struct.pack('<Q',c%P)
sha=hashlib.sha256(raw).hexdigest();prefix=Path('/tmp/as4-research/7668_localized_module_control');fn=Path(str(prefix)+'_matrix.bin.gz');fn.write_bytes(gzip.compress(bytes(raw),mtime=0))
exe='work/7667_fixed_GF_source_image_weak_popov';proc=subprocess.run([exe,str(fn),str(prefix),sha],capture_output=True,text=True);Path('work/7668_control_native.txt').write_text(proc.stdout+proc.stderr);assert proc.returncode==0,(proc.returncode,proc.stdout,proc.stderr)
r=json.load(open(str(prefix)+'_report.json'));assert r['target_membership_over_localized_finite_field']==[True,True,False];assert r['raw_source_index_degree']==2 and r['saturated_index_degree']==1
# Exact rational identities: T0=(s1-s2/x)/(x-2), T1=s2/x.
# T2 fails after evaluation x=1: all source second coordinates zero; all six SF nonzero.
assert all((a+b)%P for a,b in SF)
rejections=[]
for name,data,expected in [('wrong_sha',fn.read_bytes(),'0'*64),('trailer_minus1',fn.read_bytes()[:-1],sha),('trailer_minus8',fn.read_bytes()[:-8],sha)]:
 path=Path(str(prefix)+'_'+name+'.gz');path.write_bytes(data);q=subprocess.run([exe,str(path),str(prefix)+'_'+name,expected],capture_output=True,text=True);assert q.returncode!=0;rejections.append({'name':name,'returncode':q.returncode,'error':q.stderr.strip()})
result={'status':'PASS_INDEPENDENT_EXACT_LOCALIZED_MODULE_TOY_AND_UNKNOWN_FACTOR_NOT_INVERTED','independent_exact_membership':[True,True,False],'raw_index_degree':2,'saturated_index_degree':1,'known_unit_identity_T0':'(s1-s2/x)/(x-2)','known_unit_identity_T1':'s2/x','nonmembership_T2':'At x=1 all sources have second coordinate zero, while T2 second coordinate is 1 and all six known factors are nonzero.','native_report':r,'negative_controls':rejections,'scope':'Independent small exact module only; no actual characteristic-zero membership claimed.'}
Path('work/7668_independent_localized_module_control_certificate.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],flush=True)
