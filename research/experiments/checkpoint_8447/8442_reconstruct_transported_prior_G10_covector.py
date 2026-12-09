from pathlib import Path
import json,gzip,hashlib,struct,os,subprocess,importlib,time,resource
reader=importlib.import_module('7953_compile_discovery_traces_to_full_R_circuit');c=json.load(open('work/8121_sparse_source_candidate_chain.json'));assert c['active_raw_sha256']=='f14f64248ebb9e7db172afc59f9e4f6153fbd2ffa133f568e49c5b47b1e9d70b'
assert json.load(open('work/8441_formal_transport_independent_certificate.json'))['status'].startswith('PASS_');start=time.monotonic()
def save(path,raw):Path(path).write_bytes(gzip.compress(raw,mtime=0));return hashlib.sha256(raw).hexdigest()
def parse_G(cycle):
 raw=gzip.open(cycle['literal_trace_file'],'rb').read();assert hashlib.sha256(raw).hexdigest()==cycle['literal_trace_raw_sha256'];r=reader.Reader(raw);assert(r.u32(),r.u32())==(0x41533454,27);ns,nt=r.u32(),r.u32();assert r.text()==cycle['input_raw_sha256'];keys=[r.u32()for _ in range(ns+nt)];assert r.u32()==3;A,pr=r.u32(),r.u64();donors={}
 for _ in range(r.u32()):key=r.u32();w,s=r.item();assert w==0;donors[key]=s
 pk,pivot=r.col();assert pk==A;remaining=[key for key in keys if key!=A];assert r.u32()==len(remaining);mu={}
 for expected in remaining:
  key,col=r.col();assert key==expected and(not col or list(col)==[pr]);mu[key]=next(iter(col.values()))if col else None
 assert r.u32()==2**32-1 and r.u32()==1 and r.text()==cycle['output_raw_sha256'] and r.u32()==ns-1 and r.u32()==nt;r.text();assert r.p==len(raw)
 return ns,nt,A,keys,remaining,mu,donors
old=next(x for x in c['cycles']if x['index']==20);E=next(x for x in c['cycles']if x['index']==21);G=c['cycles'][-1];assert G['index']==23
ns,nt,A,keys,remaining,mu,donors=parse_G(old);assert A==210
raw=struct.pack('<IIII',0x41533456,21,ns-1,nt)
for key in remaining:raw+=struct.pack('<II',key,int(mu[key]is not None))+(mu[key]or b'')
base='work/8442_prior_G10_formal_base.bin.gz';bh=save(base,raw)
ops=gzip.open(E['literal_trace_file'],'rb').read();assert hashlib.sha256(ops).hexdigest()==E['literal_trace_raw_sha256'];assert struct.unpack('<III',ops[:12])==(0x41533445,28,21) and struct.unpack('<I',ops[12:16])[0]==64 and ops[16:80].decode()==E['input_raw_sha256'];rebased=ops[:16]+bh.encode()+ops[80:];assert rebased[80:]==ops[80:];opfile='work/8442_exact_E21_covector_ops.bin.gz';oh=save(opfile,rebased);prefix='work/8442_formal_E21'
def limits():resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2))
def run(args,fds=()):
 q=subprocess.run(args,pass_fds=fds,capture_output=True,text=True,timeout=120,preexec_fn=limits);assert q.returncode==0,(args,q.stdout,q.stderr)
fd=os.memfd_create('as4_formal_covector_E_P',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);run(['work/8014_raw_source_E',base,opfile,prefix,bh,oh,f'/proc/self/fd/{fd}'],[fd]);P=json.load(open(prefix+'_report.json'));rawE=os.pread(fd,os.fstat(fd).st_size,0);assert hashlib.sha256(rawE).hexdigest()==P['output_raw_sha256'];run(['work/7978_source_E',base,opfile,f'/proc/self/fd/{fd}',prefix+'_V',bh,oh,P['output_raw_sha256'],'verify'],[fd]);os.close(fd)
fd=os.memfd_create('as4_formal_covector_E_fresh_W',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);run(['work/7989_materialize_E_raw',base,opfile,f'/proc/self/fd/{fd}',bh,oh,P['output_raw_sha256'],prefix+'_W.json'],[fd]);assert os.pread(fd,len(rawE),0)==rawE;os.close(fd);covpath='work/8442_after_E21_formal_covector.bin.gz';eh=save(covpath,rawE)
rr=reader.Reader(rawE);assert(rr.u32(),rr.u32())==(0x41533456,21);es,en=rr.u32(),rr.u32();scalar_cols={}
for _ in range(es+en):key,col=rr.col();scalar_cols[key]=col
assert not scalar_cols[282]
gs,gn,ga,gkeys,gremaining,gmu,gdonors=parse_G(G);assert gs==es and gn==en and ga==1464 and gkeys==remaining and set(gdonors)=={282};assert gmu[178]is None and gmu[1419]is None
rawM=struct.pack('<IIII',0x41533456,21,gs-1,gn)
for key in gremaining:rawM+=struct.pack('<II',key,int(gmu[key]is not None))+(gmu[key]or b'')
mp='work/8442_actual_G11_multiplier_scalars.bin.gz';mh=save(mp,rawM);run(['work/8441_native',covpath,mp,'work/8442_current_G10_fill_covector',eh,mh,str(ga),c['active_raw_sha256']]);out=json.load(open('work/8442_current_G10_fill_covector.json'));out.update(literal_trace_raw_sha256=G['literal_trace_raw_sha256'],source_trace_chain=dict(G10=old['literal_trace_raw_sha256'],E21=E['literal_trace_raw_sha256'],G11=G['literal_trace_raw_sha256']),actual_E21_coefficients_byte_identical_after_rebasing_only_scalar_input_SHA=True,actual_G11_AXPY_donor282_formal_coefficient_zero=True,coordinate_extension36_does_not_change_source_coefficients=True,actual_matrix_operation_applied=False);Path('work/8442_current_G10_fill_covector.json').write_text(json.dumps(out,indent=2)+'\n')
by={r['source']:r for r in out['records']};m=importlib.import_module('8218_univariate_quotient_lift');assert m.poly(by[178]['N'])==m.k*m.k+m.k+1 and max(b for a,b,n in by[1419]['N'])==3
actual=json.load(open('work/8427_actual_G11_row4144_numerators.json'));sizes={(key,word)for key,word,n,d in actual['source_cell_sizes']};assert(178,4144)not in sizes and(1419,4144)not in sizes
Path('work/8442_formal_transport_actual_binding_certificate.json').write_text(json.dumps(dict(status='PASS_EXACT_PRIOR_FILL_COVECTOR_TRANSPORT_THROUGH_ACTUAL_E21_AND_G11_NOT_ACTUAL_REMAINING_ROW',actual_matrix_raw_sha256=c['active_raw_sha256'],formal_covector='work/8442_current_G10_fill_covector.json',all_formal_update_ZZ=out['all_formal_R_scalar_ZZ'],formal_E21_native_P_V_actual_delete_fresh_W=True,actual_provider178_and1419_zero_at_unitizing_row4144=True,all_actual_G_trace_hashes_verified=True,actual_matrix_operation_applied=False,seconds=time.monotonic()-start),indent=2)+'\n');print('PRIOR_FILL_EXACT_TRANSPORT_PASS',len(out['records']),out['formal_NN'],time.monotonic()-start,flush=True)
