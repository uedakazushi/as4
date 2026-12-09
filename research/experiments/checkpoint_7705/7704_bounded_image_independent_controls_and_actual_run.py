from pathlib import Path
import json,gzip,struct,hashlib,subprocess
p=1009;SF=[(0,1),(-2,1),(-4,1),(36,-5),(-24,10),(24,26)];cols=[[[1],[]],[[0,1],[-1,1]],[[],[0,-1,1]],[[1],[]],[[],[-1,1]],[[],[1]]];keys=[1,2,3,6000,6001,6002];raw=bytearray(struct.pack('<IIQqIII',0x41533455,2,p,5,2,3,3));raw+=struct.pack('<QQ',16,256)
for a,b in SF:raw+=struct.pack('<QQ',a%p,b%p)
for key,C in zip(keys,cols):
 raw+=struct.pack('<I6q',key,0,0,0,0,0,0)
 for F in C:
  raw+=struct.pack('<I',len(F))
  for c in F:raw+=struct.pack('<Q',c%p)
sha=hashlib.sha256(raw).hexdigest();prefix='/tmp/as4-research/7704_bounded_image_control';matrix=prefix+'_matrix.bin.gz';Path(matrix).write_bytes(gzip.compress(raw,mtime=0));exe='work/7704_unprojected144_bounded_polynomial_source_image';q=subprocess.run([exe,matrix,prefix,'3',sha],capture_output=True,text=True);assert q.returncode==0,q.stderr;R=json.load(open(prefix+'_report.json'));assert R['target_membership_in_bounded_polynomial_source_span']==[True,True,False]and R['coefficient_map_rank']==7 and R['cokernel_dimension']==1;negative=[]
for n in[1,8]:
 f=prefix+'_trailer'+str(n)+'.gz';Path(f).write_bytes(Path(matrix).read_bytes()[:-n]);q=subprocess.run([exe,f,prefix+'_bad'+str(n),'3',sha],capture_output=True,text=True);assert q.returncode;negative.append('trailer'+str(n))
q=subprocess.run([exe,matrix,prefix+'_wrongSHA','3','0'*64],capture_output=True,text=True);assert q.returncode;negative.append('wrongRAWsha');R.update(status='PASS_BOUNDED_SOURCE_COEFFICIENT_MAP_INDEPENDENT_EXACT_TOY',negative_controls=negative,exact_toy_reason='First coordinate arbitrary through degree3; second coordinate divisible by x-1, giving rank4+3=7. Targets e1 and (x-2)*(0,x-1) belong. Target e2 fails at x=1.');Path('work/7704_bounded_image_control_certificate.json').write_text(json.dumps(R,indent=2)+'\n');print(R['status'],flush=True)
A=json.load(open('work/7691_unprojected144_GF_export_report.json'));prefix='/tmp/as4-research/7704_actual_C0_unprojected144_degree35'
with open('work/7704_actual_bounded_image.txt','w')as f:subprocess.run([exe,'/tmp/as4-research/7691_fixed_kappa5_unprojected144_p1000000007_matrix.bin.gz',prefix,'35',A['output_raw_sha256']],stdout=f,stderr=subprocess.STDOUT,check=True)
R=json.load(open(prefix+'_report.json'));Path('work/7704_actual_bounded_image_degree35_report.json').write_text(json.dumps(R,indent=2)+'\n');print(R,flush=True)
