from pathlib import Path
import importlib.util,struct,gzip,hashlib,json,subprocess,copy,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
spec=importlib.util.spec_from_file_location('circuit_compiler','work/7953_compile_discovery_traces_to_full_R_circuit.py')
compiler=importlib.util.module_from_spec(spec);spec.loader.exec_module(compiler)
checks=0;cases=[]
for version,parent,prefix in [
 (24,'/tmp/as4-research/7860_triangular_first_matrix.bin.gz','/tmp/as4-research/7860_triangular_batch4'),
 (27,'/tmp/as4-research/7959_codec_multi_source_v2_input.gz','/tmp/as4-research/7959_codec_multi_source_v2')]:
 R=json.load(open(prefix+'_report.json'));sha=hashlib.sha256(gzip.open(parent,'rb').read()).hexdigest()
 trace=prefix+'_trace.bin.gz';th=hashlib.sha256(gzip.open(trace,'rb').read()).hexdigest()
 base='/tmp/as4-research/7964_trace'+str(version)
 ledger=dict(projected_root_raw_sha256=sha,full_parent_raw_sha256=sha,full_parent_prefix=base,active_raw_sha256=R['output_raw_sha256'],cycles=[dict(input_raw_sha256=sha,output_prefix=prefix,output_raw_sha256=R['output_raw_sha256'],literal_trace_raw_sha256=th,completed_steps=R['completed_steps'])])
 lp=base+'_ledger.json';Path(lp).write_text(json.dumps(ledger));cp=base+'_circuit.gz';report=compiler.compile_chain(lp,cp)
 # Separate symbolic decoder and scalar replay, with the original full matrix.
 cols=decode(parent)[0];state=copy.deepcopy(cols)
 out=prefix+'_matrix.bin.'+('gz'if version==24 else'zst')
 if version==27:
  rawout=subprocess.run(['zstd','-d','-c',out],capture_output=True,check=True).stdout
  path=base+'_oracle_output.gz';save(path,rawout);expected=decode(path)[0]
 else:expected=decode(out)[0]
 raw=gzip.open(cp,'rb').read();at=0
 def rd(n):
  global at
  z=raw[at:at+n];assert len(z)==n;at+=n;return z
 def u32():return struct.unpack('<I',rd(4))[0]
 def string():return rd(u32()).decode()
 def coefficient():
  assert struct.unpack('<Q',rd(8))[0]==0
  q=S.Rational(string());e=struct.unpack('<21q',rd(168));N=0
  for _ in range(u32()):
   ex=u32();N+=S.Integer(string())*k**(ex&255)*t**(ex>>8)
  return q*N*S.prod(f**ee for f,ee in zip(SF,e))
 assert [u32()for _ in range(3)]==[0x41533457,31,21];ns,nt=u32(),u32()
 assert string()==sha;keys=[u32()for _ in range(ns+nt)];assert keys==list(cols)
 words=sorted({w for col in cols.values()for w in col})
 for _ in range(u32()):
  typ,key,n=u32(),u32(),u32();weights={}
  for _ in range(n):j=u32();weights[j]=coefficient()
  if typ==1:
   for w in words:state[key][w]=S.cancel(state[key].get(w,0)-sum(v*state[j].get(w,0)for j,v in weights.items()));checks+=1
  else:
   pivot=state[key].copy()
   for j,v in weights.items():
    for w in words:state[j][w]=S.cancel(state[j].get(w,0)-v*pivot.get(w,0));checks+=1
   del state[key]
 assert u32()==2**32-1 and string()=='all_full_actual_targets_must_be_zero' and at==len(raw)
 for target in keys[-nt:]:
  for w in words:assert S.cancel(state[target].get(w,0)-expected[target].get(w,0))==0;checks+=1
 target_zero=all(S.cancel(v)==0 for key in keys[-nt:]for v in state[key].values())
 rc=subprocess.run(['work/7947_verify_full_target_R_linear_circuit',parent,cp,base+'_native',sha,report['circuit_raw_sha256']],capture_output=True,text=True)
 assert rc.returncode==(0 if target_zero else 1),(version,rc.stdout,rc.stderr)
 cases.append(dict(trace_version=version,compiled_operations=report['source_operations_after_trimming'],needed_sources=report['needed_initial_sources'],native_result=rc.returncode,all_target_coordinates_equal_independent_original_trace_output=True))
Path('work/7964_trace_compiler_independent_compatibility.json').write_text(json.dumps(dict(status='PASS_TRACE24_AND27_TRIMMED_R_CIRCUIT_ALL_SYMBOLIC_TARGET_COORDINATES',independent_sympy_identities=checks,cases=cases),indent=2)+'\n')
print('TRACE24_AND27_CIRCUIT_INDEPENDENT_PASS',checks,cases)
