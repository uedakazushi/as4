from pathlib import Path
import gzip,hashlib,json,subprocess,struct,importlib.util,copy
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
base='/tmp/as4-research/7991_E_compiler_v2';root=base+'_root';A=decode('/tmp/as4-research/7974_preconditioner_input.gz')[0]
for w in [16,256,4096]:A[6000][w]=k*t+16
C={5:{**A[20],1:1},**A};parent=root+'_matrix.bin.gz';ih=save(parent,matrix(C,4))
scalar=base+'_donor.gz';sh=save(scalar,struct.pack('<IIII',0x41533456,21,0,1)+struct.pack('<II',20,1)+item(0,1))
first=base+'_first';subprocess.run(['work/7957_codec',parent,scalar,first,ih,sh,'5','1'],check=True,stdout=subprocess.DEVNULL);P=json.load(open(first+'_report.json'))
raw=bytearray(gzip.open('/tmp/as4-research/7974_preconditioner_good_accepted_ops.bin.gz','rb').read());assert struct.unpack_from('<I',raw,12)[0]==64;raw[16:80]=P['output_raw_sha256'].encode();ops=base+'_source_ops.gz';opsha=save(ops,raw)
middle=base+'_middle';subprocess.run(['work/7977_source_E',first+'_matrix.bin.zst',ops,middle,P['output_raw_sha256'],opsha],check=True,stdout=subprocess.DEVNULL);E=json.load(open(middle+'_report.json'))
last=base+'_last';subprocess.run(['work/7985_codec',middle+'_matrix.bin.zst',last,E['output_raw_sha256'],'1','16','30'],check=True,stdout=subprocess.DEVNULL);G=json.load(open(last+'_report.json'))
subprocess.run(['work/7986_codec',middle+'_matrix.bin.zst',last+'_trace.bin.gz',last+'_matrix.bin.zst',base+'_last_literal_check',E['output_raw_sha256'],G['trace_raw_sha256'],G['output_raw_sha256'],'verify'],check=True,stdout=subprocess.DEVNULL)
assert G['all_targets_zero']
chain=dict(projected_root_raw_sha256=ih,full_parent_raw_sha256=ih,full_parent_prefix=root,active_raw_sha256=G['output_raw_sha256'],cycles=[
 dict(output_prefix=first,input_raw_sha256=ih,output_raw_sha256=P['output_raw_sha256'],literal_trace_raw_sha256=P['trace_raw_sha256'],completed_steps=1),
 dict(output_prefix=middle,input_raw_sha256=P['output_raw_sha256'],output_raw_sha256=E['output_raw_sha256'],literal_trace_file=ops,literal_trace_raw_sha256=opsha,completed_steps=0),
 dict(output_prefix=last,input_raw_sha256=E['output_raw_sha256'],output_raw_sha256=G['output_raw_sha256'],literal_trace_raw_sha256=G['trace_raw_sha256'],completed_steps=1)])
lp=base+'_ledger.json';Path(lp).write_text(json.dumps(chain));sp=importlib.util.spec_from_file_location('compiler','work/7953_compile_discovery_traces_to_full_R_circuit.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);cp=base+'_circuit.gz';report=m.compile_chain(lp,cp)
r=m.Reader(gzip.open(cp,'rb').read());assert [r.u32()for _ in range(3)]==[0x41533457,31,21];ns,nt=r.u32(),r.u32();assert r.text()==ih;keys=[r.u32()for _ in range(ns+nt)]
state=copy.deepcopy(C);words=[1,16,256,4096];checks=0;epos=None
for _ in range(r.u32()):
 typ,key,n=r.u32(),r.u32(),r.u32();weights={}
 for _ in range(n):
  j=r.u32();start=r.p;assert r.u64()==0;q=S.Rational(r.text());ee=struct.unpack('<21q',r.get(168));N=0
  for _ in range(r.u32()):
   ex=r.u32();length=r.u32();pos=r.p;co=r.get(length);N+=int(co)*k**(ex&255)*t**(ex>>8)
   if typ==1:epos=(pos,length,co)
  weights[j]=q*N*S.prod(f**e for f,e in zip(SF,ee))
 if typ==1:
  for w in words:state[key][w]=S.cancel(state[key].get(w,0)-sum(v*state[j].get(w,0)for j,v in weights.items()));checks+=1
 else:
  pivot=state[key].copy()
  for j,v in weights.items():
   for w in words:state[j][w]=S.cancel(state[j].get(w,0)-v*pivot.get(w,0));checks+=1
  del state[key]
assert all(S.cancel(state[6000].get(w,0))==0 for w in words)
assert report['needed_initial_sources']==[20,30] and report['source_operations_after_trimming']==2 and epos is not None
q=subprocess.run(['work/7947_verify_full_target_R_linear_circuit',parent,cp,base+'_native',ih,report['circuit_raw_sha256']],capture_output=True,text=True);assert q.returncode==0,(q.stdout,q.stderr)
bad=bytearray(gzip.open(cp,'rb').read());pos,length,co=epos;assert length==1;bad[pos]=ord('3')if co!=b'3'else ord('4')
path=base+'_changed_E_coefficient.gz';bh=save(path,bad);q=subprocess.run(['work/7947_verify_full_target_R_linear_circuit',parent,path,base+'_bad_native',ih,bh],capture_output=True,text=True);assert q.returncode==1,(q.stdout,q.stderr)
Path('work/7991_source_E_compiler_end_to_end_control.json').write_text(json.dumps(dict(status='PASS_AS4E28_BETWEEN_TRACE27_AND24_THEN_FULL_ORIGINAL_TARGET_ZERO_CIRCUIT_AND_FRESH_SHA_TAMPER_REJECTION',independent_sympy_updates=checks,compiled_operations=2,needed_original_sources=[20,30],all_full_target_coordinates_zero=True,changed_source_E_coefficient_fresh_SHA_rejected=True),indent=2)+'\n')
print('AS4E28_FULL_R_CIRCUIT_END_TO_END_PASS',checks)
