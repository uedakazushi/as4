from pathlib import Path
import struct,gzip,hashlib,json,subprocess
SF=[(0,1),(-2,1),(-4,1),(36,-5),(-24,10),(24,26)];keys=[1,2,3,6000,6001,6002];cols=[[[1],[]],[[0,1],[-1,1]],[[],[0,-1,1]],[[1],[]],[[],[-1,1]],[[],[-1,1]]];raw=bytearray(struct.pack('<IIqIII',0x41533455,5,5,2,3,3));raw+=struct.pack('<QQ',16,256)
def string(out,x):s=str(x).encode();out.extend(struct.pack('<I',len(s)));out.extend(s)
for f in SF:raw+=struct.pack('<qq',*f)
for key,C in zip(keys,cols):
 raw+=struct.pack('<I6q',key,0,0,0,0,0,0)
 for F in C:
  string(raw,1);raw+=struct.pack('<I',len(F))
  for n in F:string(raw,n)
sha=hashlib.sha256(raw).hexdigest();prefix='/tmp/as4-research/7712_QQ_short_solve_control';matrix=prefix+'_matrix.bin.gz';Path(matrix).write_bytes(gzip.compress(raw,mtime=0));profile='/tmp/as4-research/7710_profile_control_profile.bin.gz';P=json.load(open('/tmp/as4-research/7710_profile_control_profile_report.json'));profileSHA=P['profile_raw_sha256'];records=[];hashes=[]
for algorithm in['dixon','fraction_free','multi_mod']:
 out=prefix+'_'+algorithm;args=['work/7711_solve_exact_QQ_bounded_source_witness',matrix,profile,out,sha,profileSHA,algorithm];q=subprocess.run(args,capture_output=True,text=True);Path('work/7712_control_'+algorithm+'.txt').write_text(q.stdout+q.stderr);assert q.returncode==0,q.stderr;R=json.load(open(out+'_report.json'));assert R['selected_source_variable_rank']==7;hashes.append(R['witness_raw_sha256']);q=subprocess.run(['work/7699_verify_exact_QQ_source_witnesses',matrix,out+'_witness.bin.gz',out+'_verified',sha,R['witness_raw_sha256']],capture_output=True,text=True);assert q.returncode==0,q.stderr;V=json.load(open(out+'_verified_report.json'));assert V['QQ_polynomial_identities']==6 and V['target_plusone_rejections']==3;records.append(V)
assert len(set(hashes))==1
negative=[]
for name,index in [('wrong_QQ_matrix_SHA',4),('wrong_profile_SHA',5)]:
 a=args.copy();a[index]='0'*64;a[3]=prefix+'_'+name;q=subprocess.run(a,capture_output=True,text=True);assert q.returncode;negative.append(name)
r=dict(status='PASS_EXACT_QQ_SHORT_SOURCE_SYSTEM_THREE_SOLVERS_AND_INDEPENDENT_FULL_IDENTITIES',algorithms=['dixon','fraction_free','multi_mod'],same_exact_witness_raw_sha256=hashes[0],verified_runs=records,negative_controls=negative,scope='Small exact fixtures only. Actual981-variable selected solve and all144 source identities remain pending.');Path('work/7712_exact_QQ_short_solve_control_certificate.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],flush=True)
