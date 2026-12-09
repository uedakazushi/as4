from pathlib import Path
import struct,gzip,hashlib,json,subprocess
SF=[(0,1),(-2,1),(-4,1),(36,-5),(-24,10),(24,26)];cols=[[[0,-1,1],[]],[[-2,1],[-1,1]],[[],[0,-1,1]],[[1],[]],[[],[-1,1]],[[],[-1,1]]];keys=list(range(1,7));raw=bytearray(struct.pack('<IIqIII',0x41533455,5,5,2,3,3));raw+=struct.pack('<QQ',16,256)
def string(out,s):b=str(s).encode();out.extend(struct.pack('<I',len(b)));out.extend(b)
def poly(out,N,den=1):
 string(out,den);out.extend(struct.pack('<I',len(N)))
 for n in N:string(out,n)
for a,b in SF:raw+=struct.pack('<qq',a,b)
for key,C in zip(keys,cols):
 raw+=struct.pack('<I6q',key,0,0,0,0,0,0)
 for N in C:poly(raw,N)
Msha=hashlib.sha256(raw).hexdigest();prefix='/tmp/as4-research/7700_QQ_witness_control';matrix=prefix+'_matrix.bin.gz';Path(matrix).write_bytes(gzip.compress(raw,mtime=0));wr=bytearray(struct.pack('<IIqIII',0x41533455,7,5,2,3,3));string(wr,Msha)
for key in keys:wr+=struct.pack('<I',key)
for a,b in SF:wr+=struct.pack('<qq',a,b)
# Exact independent identities: T0=s1/(x-2)-s2/(x(x-2)), T1=T2=s2/x.
zero=([0]*6,[]);weights=[[zero,([0,-1,0,0,0,0],[1]),([-1,-1,0,0,0,0],[-1])],[zero,zero,([-1,0,0,0,0,0],[1])],[zero,zero,([-1,0,0,0,0,0],[1])]]
for t,W in enumerate(weights):
 wr+=struct.pack('<I',keys[3+t])
 for e,N in W:wr+=struct.pack('<6q',*e);poly(wr,N)
witness=prefix+'_witness.bin.gz';Path(witness).write_bytes(gzip.compress(wr,mtime=0));Wsha=hashlib.sha256(wr).hexdigest();args=['work/7699_verify_exact_QQ_source_witnesses',matrix,witness,prefix,Msha,Wsha];q=subprocess.run(args,capture_output=True,text=True);Path('work/7700_QQ_control_native.txt').write_text(q.stdout+q.stderr);assert q.returncode==0,q.stderr;r=json.load(open(prefix+'_report.json'));assert r['QQ_polynomial_identities']==6 and r['target_plusone_rejections']==3;neg=[]
for name,idx in [('wrong_matrix_SHA',4),('wrong_witness_SHA',5)]:
 a=args.copy();a[idx]='0'*64;a[3]=prefix+'_'+name;q=subprocess.run(a,capture_output=True,text=True);assert q.returncode;neg.append(name)
for n in[1,8]:
 path=prefix+'_witness_trailer'+str(n)+'.gz';Path(path).write_bytes(Path(witness).read_bytes()[:-n]);a=args.copy();a[2]=path;a[3]=prefix+'_reject_trailer'+str(n);q=subprocess.run(a,capture_output=True,text=True);assert q.returncode;neg.append('missing_witness_trailer'+str(n))
changed=bytearray(wr);assert changed[-1:]==b'1';changed[-1:]=b'2';path=prefix+'_changed_coefficient.gz';Path(path).write_bytes(gzip.compress(changed,mtime=0));a=args.copy();a[2]=path;a[3]=prefix+'_changed_coefficient';a[5]=hashlib.sha256(changed).hexdigest();q=subprocess.run(a,capture_output=True,text=True);assert q.returncode and 'RESIDUAL' in q.stderr;neg.append('actual_witness_coefficient_changed_with_correct_new_hash')
r.update(status='PASS_EXACT_QQ_SOURCE_WITNESS_VERIFIER_INDEPENDENT_KNOWN_UNIT_TOY_AND_NEGATIVES',negative_controls=neg,independent_exact_formulas=['s1/(x-2)-s2/(x*(x-2))','s2/x','s2/x']);Path('work/7700_exact_QQ_source_witness_control_certificate.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],flush=True)
