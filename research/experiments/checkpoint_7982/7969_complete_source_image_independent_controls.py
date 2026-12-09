from pathlib import Path
import importlib.util,struct,gzip,hashlib,json,subprocess,copy
sp=importlib.util.spec_from_file_location('image_builder','work/7968_build_complete_source_virtual_image.py');b=importlib.util.module_from_spec(sp);sp.loader.exec_module(b)
base='/tmp/as4-research/7969_image';exe='work/7967_verify_complete_source_virtual_image'
parent='/tmp/as4-research/7860_triangular_first_matrix.bin.gz';sha=hashlib.sha256(gzip.open(parent,'rb').read()).hexdigest()
cases=[]
def run(path,h,label,ok):
 q=subprocess.run([exe,path,base+'_'+label+'.json',h],capture_output=True,text=True)
 assert(q.returncode==0)==ok,(label,q.stdout,q.stderr);cases.append(dict(label=label,returncode=q.returncode))
for steps in [2,4]:
 prefix='/tmp/as4-research/7860_triangular_batch'+str(steps);R=json.load(open(prefix+'_report.json'));trace=prefix+'_trace.bin.gz';th=hashlib.sha256(gzip.open(trace,'rb').read()).hexdigest();specs=[(trace,th)];keep={16,256,4096,65536};path=base+'_'+str(steps)+'.vinput'
 b.build(path,parent,sha,R['output_raw_sha256'],keep,specs);run(path,R['output_raw_sha256'],'all_sources_and_targets_'+str(steps),True)
 report=json.load(open(base+'_all_sources_and_targets_'+str(steps)+'.json'));assert report['sources']==6-steps and report['targets']==2
 # Independently filter an unpivoted canonical coordinate.
 free_rows=keep-{frame[1]for frame in b.extract(trace,th)[-1]}
 if not free_rows:continue
 omitted=max(free_rows)
 raw=gzip.open(prefix+'_matrix.bin.gz','rb').read();r=b.mod.Reader(raw)
 header=r.get(16);out=header
 for _ in range(8-steps):
  key,col=r.col();out+=b.col(key,{w:v for w,v in col.items()if w!=omitted})
 assert r.p==len(raw)
 projected_sha=hashlib.sha256(out).hexdigest();p=base+'_projected'+str(steps)+'.vinput'
 b.build(p,parent,sha,projected_sha,keep-{omitted},specs);run(p,projected_sha,'independent_retained_canonical_bytes_'+str(steps),True)
for label,bs,ls in [('wrong_full_base_RAW','0'*64,R['output_raw_sha256']),('wrong_logical_RAW',sha,'0'*64)]:
 p=base+'_'+label+'.vinput';b.build(p,parent,bs,ls,keep,specs);run(p,ls,label,False)
raw=Path(path).read_bytes()
for label,data in [('descriptor_trailing',raw+b'x'),('descriptor_truncated',raw[:-1])]:
 p=base+'_'+label+'.vinput';Path(p).write_bytes(data);run(p,R['output_raw_sha256'],label,False)
original=b.extract
def bad_source_multiplier(path,h):
 keys,ns,nt,ish,osh,frames=original(path,h);frames=copy.deepcopy(frames)
 assert 50 in frames[0][3];del frames[0][3][50]
 return keys,ns,nt,ish,osh,frames
b.extract=bad_source_multiplier
p=base+'_source_only_omission.vinput';b.build(p,parent,sha,R['output_raw_sha256'],keep,specs)
run(p,R['output_raw_sha256'],'source_only_multiplier_omission_targets_unchanged',False)
def bad_target_source(path,h):
 keys,ns,nt,ish,osh,frames=original(path,h);pc,pr,pivot,mu=frames[0];frames[0]=(6000,pr,pivot,{k:v for k,v in mu.items()if k!=6000})
 return keys,ns,nt,ish,osh,frames
b.extract=bad_target_source
p=base+'_target_source.vinput';b.build(p,parent,sha,R['output_raw_sha256'],keep,specs);run(p,R['output_raw_sha256'],'target_removed_as_source_forbidden',False)
Path('work/7969_complete_source_image_control_certificate.json').write_text(json.dumps(dict(status='PASS_COMPLETE_SOURCE_IMAGE_LOGICAL_RAW_AND_ALL_SOURCE_ROLE_CONTROLS',cases=cases,all_source_columns_including_nonzero_sources_checked=True,source_only_error_rejected_even_when_target_coefficients_unchanged=True,reference_independent_sympy_controls='work/7860_small_pool_batch_independent_control_certificate.json',actual_research_matrix_checked=False),indent=2)+'\n')
print('COMPLETE_SOURCE_IMAGE_CONTROLS_PASS',cases)
