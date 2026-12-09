from pathlib import Path
import json,sys,importlib,subprocess,gzip,hashlib,struct,os,fcntl,time,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
sys.path.insert(0,'work');compiler=importlib.import_module('8143_sparse_pool_R_circuit_compiler_with_subsets');cache=importlib.import_module('8144_nested_candidate_pool_compressed_loader')
base='work/8145_subset_controls_'+str(time.time_ns());C={20:{16:S.Integer(1),64:k+7,256:S.Integer(5)},30:{16:S.Integer(1),64:k+8,256:t+8},40:{16:t+9,64:k+9,256:S.Integer(1)},50:{16:t+7,64:k*k+1,256:S.Integer(2)}}
for key,(a,b)in zip([6000,6001,6002],[(2,3),(-k,t-2),(7,-k*t)]):C[key]={w:S.expand(a*C[20][w]+b*C[30][w]) for w in [16,64,256]}
parent=base+'_full.bin.gz';fullraw=matrix(C,4);fullsha=save(parent,fullraw)
F=dict(full_parent_raw_sha256=fullsha,projected_root_raw_sha256=fullsha,active_raw_sha256=fullsha,initial_keys=list(C),targets=3,cycles=[]);fp=base+'_full_ledger.json';Path(fp).write_text(json.dumps(F))
def run(args,fds=(),ok=True):
 p=subprocess.run(args,pass_fds=fds,capture_output=True,text=True,timeout=60);assert(p.returncode==0)==ok,(args,p.stdout,p.stderr);return p
def source_list(prefix,ih,ns,keys):
 raw=struct.pack('<III',0x41533453,35,21)+txt(ih)+struct.pack('<III',ns,3,len(keys))+struct.pack('<'+'I'*len(keys),*keys)+struct.pack('<I',2**32-1)+txt('candidate_source_subset_all_parent_rows_and_targets_retained')
 path=prefix+'_sources.bin';Path(path).write_bytes(raw);return path,hashlib.sha256(raw).hexdigest()
def subset(inp,ih,n0,ns,keys,prefix,parent_image):
 spec,sh=source_list(prefix,ih,ns,keys);fd=cache.new_cache()
 run(['work/8118_materialize_candidate_source_subset',inp,spec,prefix,ih,sh,f'/proc/self/fd/{fd}'],[fd]);P=json.load(open(prefix+'_report.json'));oh=P['output_raw_sha256'];n=P['output_RAW_bytes'];identity=cache.seal_and_check(fd,oh,n,prefix+'_Pseal',meta=dict(sources=len(keys),targets=3))
 with cache.alias(fd)as actual:run(['work/8118_verify_restore_candidate_source_subset',inp,spec,actual,prefix+'_V',ih,sh,oh,'verify'],[fd])
 os.close(fd);fd=cache.new_cache(n)
 run(['work/8118_verify_restore_candidate_source_subset',inp,spec,f'/proc/self/fd/{fd}',prefix+'_W',ih,sh,oh,'restore'],[fd]);W=cache.seal_and_check(fd,oh,n,prefix+'_Wseal',meta=dict(sources=len(keys),targets=3));assert W['compressed_sha256']==identity['compressed_sha256']
 physical=prefix+'_matrix.bin.zst';Path(physical).write_bytes(os.pread(fd,os.fstat(fd).st_size,0));os.close(fd)
 descriptor=prefix+'_image.json';d=dict(kind='source_subset_candidate_root',full_parent_image=parent_image,full_parent_raw_sha256=ih,full_parent_RAW_bytes=n0,source_list_file=spec,source_list_raw_sha256=sh,output_raw_sha256=oh,output_RAW_bytes=n,sources=len(keys),targets=3);Path(descriptor).write_text(json.dumps(d))
 return physical,oh,n,descriptor,spec,sh,P
root,rootsha,rootn,rootimage,_,_,_=subset(parent,fullsha,len(fullraw),4,[20,30,40],base+'_root',parent)
L=dict(full_parent_raw_sha256=fullsha,projected_root_raw_sha256=rootsha,active_raw_sha256=rootsha,initial_keys=[20,30,40,6000,6001,6002],targets=3,cycles=[])
def gauss(inp,ih,n0,ns,prefix,parent_image):
 fd=os.memfd_create('as4_subset_controls_G_P',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
 run(['work/7997_raw_unit_producer',inp,prefix,ih,'1','32','120',f'/proc/self/fd/{fd}'],[fd]);P=json.load(open(prefix+'_report.json'));assert P['completed_steps']==1
 trace=prefix+'_trace.bin.gz';oh=P['output_raw_sha256'];th=P['trace_raw_sha256']
 run(['work/7986_codec',inp,trace,f'/proc/self/fd/{fd}',prefix+'_V',ih,th,oh,'verify'],[fd]);os.close(fd)
 fd=os.memfd_create('as4_subset_controls_G_fresh_W',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING)
 run(['work/7995_materialize_trace24_RAW',inp,trace,f'/proc/self/fd/{fd}',prefix+'_W',ih,th,oh,'restore'],[fd]);raw=os.pread(fd,os.fstat(fd).st_size,0);assert hashlib.sha256(raw).hexdigest()==oh;os.close(fd)
 physical=prefix+'_matrix.bin.gz';save(physical,raw)
 descriptor=prefix+'_image.json';Path(descriptor).write_text(json.dumps(dict(kind='literal_unit_trace24_complete_image',parent_image=parent_image,input_raw_sha256=ih,input_RAW_bytes=n0,literal_trace_file=trace,literal_trace_raw_sha256=th,output_raw_sha256=oh,output_RAW_bytes=len(raw),sources=ns-1,targets=3)))
 cycle=dict(input_raw_sha256=ih,output_raw_sha256=oh,literal_trace_file=trace,literal_trace_raw_sha256=th,completed_steps=1,output_source_count=ns-1)
 L['cycles'].append(cycle);L['active_raw_sha256']=oh
 return physical,oh,len(raw),descriptor,P
g1,g1sha,g1n,g1image,P=gauss(root,rootsha,rootn,3,base+'_G1',rootimage)
middle,msha,mn,mimage,spec,sh,MP=subset(g1,g1sha,g1n,2,[30],base+'_middle',g1image)
L['cycles'].append(dict(kind='candidate_source_subset35',input_raw_sha256=g1sha,output_raw_sha256=msha,source_list_file=spec,source_list_raw_sha256=sh,completed_steps=0,output_source_count=1));L['active_raw_sha256']=msha
# Force descriptor-only nested subset -> G -> subset -> full physical input recovery.
fd=cache.materialize(mimage,msha,mn,base+'_nested_recovery')
assert fcntl.fcntl(fd,1034)==15;os.close(fd)
g2,g2sha,g2n,g2image,P=gauss(middle,msha,mn,1,base+'_G2',mimage);assert P['all_targets_zero']
lp=base+'_pool_ledger.json';Path(lp).write_text(json.dumps(L));report=compiler.compile_sparse_pool(fp,lp,base+'_full_R_circuit.gz');assert report['intermediate_source_subsets']==1
run(['work/7947_verify_full_target_R_linear_circuit',parent,base+'_full_R_circuit.gz',base+'_full_R',fullsha,report['circuit_raw_sha256']]);assert json.load(open(base+'_full_R.json'))['all_full_original_targets_zero']
# Check every emitted operation with independent full-coordinate symbolic arithmetic.
r=compiler.Reader(gzip.open(base+'_full_R_circuit.gz','rb').read());assert(r.u32(),r.u32(),r.u32(),r.u32(),r.u32())==(0x41533457,31,21,4,3);assert r.text()==fullsha;assert[r.u32()for _ in range(7)]==list(C)
state={key:dict(col)for key,col in C.items()};checks=0
def coefficient():
 assert r.u64()==0;q=S.Rational(r.text());e=struct.unpack('<21q',r.get(168));N=0
 for _ in range(r.u32()):ex=r.u32();N+=S.Integer(r.text())*k**(ex&255)*t**(ex>>8)
 return q*N*S.prod(f**v for f,v in zip(SF,e))
for _ in range(r.u32()):
 typ,key,count=r.u32(),r.u32(),r.u32();assert typ in [1,3];weights={}
 for _ in range(count):donor=r.u32();weights[donor]=coefficient()
 for w in [16,64,256]:state[key][w]=S.cancel(state[key].get(w,0)-sum(a*state[j].get(w,0)for j,a in weights.items()));checks+=1
assert r.u32()==2**32-1 and r.text()=='all_full_actual_targets_must_be_zero'and r.p==len(r.b)
assert all(state[key].get(w,0)==0 for key in [6000,6001,6002]for w in [16,64,256])
negative=[]
for label,keys in [('target',[6000]),('unknown',[99]),('retired_pivot',[20]),('duplicate',[30,30])]:
 badspec,bsh=source_list(base+'_bad_'+label,g1sha,2,keys);bad=json.loads(json.dumps(L));bad['cycles'][1].update(source_list_file=badspec,source_list_raw_sha256=bsh)
 p=base+'_bad_'+label+'.json';Path(p).write_text(json.dumps(bad))
 try:compiler.compile_sparse_pool(fp,p,base+'_bad.gz')
 except AssertionError:pass
 else:raise AssertionError('invalid intermediate subset accepted: '+label)
 negative.append(label)
Path('work/8145_intermediate_source_subset_certificate.json').write_text(json.dumps(dict(status='PASS_INTERMEDIATE_SOURCE_SUBSET_NATIVE_P_V_ACTUAL_DELETE_FRESH_W_NESTED_DESCRIPTOR_RECOVERY_AND_FULL_ORIGINAL_R',root_sources=3,intermediate_sources_before=2,intermediate_sources_after=1,dropped_source_had_pending_pivot_update=True,nested_subset_G_subset_descriptor_fresh_full_RAW_recovery=True,native_full_three_targets_zero=True,independent_full_coordinate_checks=checks,negative_controls=negative,full_module_equality_not_assumed=True,large_AS4_intermediate_subset_not_yet_applied=True),indent=2)+'\n');print('INTERMEDIATE_SUBSET_CONTROLS_PASS',checks)
