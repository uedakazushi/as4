from pathlib import Path
import subprocess,json,hashlib,gzip,struct,sympy as S
base='/tmp/as4-research/8117_source_selection';root='/tmp/as4-research/8116_sparse_pool_v3_full_input.gz';raw=gzip.open(root,'rb').read();sha=hashlib.sha256(raw).hexdigest()
def run(path,prefix,expected,ok=True):
 p=subprocess.run(['work/8117_weighted_GF_source_pool_selector',path,prefix,expected,'0'],capture_output=True,text=True,timeout=60);assert(p.returncode==0)==ok,(p.stdout,p.stderr);return p
run(root,base,sha);R=json.load(open(base+'.json'));assert R['GF_source_ranks']==R['GF_target_augmented_ranks']==[3,3]and R['selected_sources']==3
# Independently parse RAW column boundaries, rational values and all powers.
import sys,importlib
sys.path.insert(0,'work');reader=importlib.import_module('8115_sparse_pool_R_circuit_compiler');r=reader.Reader(raw);assert(r.u32(),r.u32())==(0x41533456,21);ns,nt=r.u32(),r.u32();cols={};costs={};NN={};k,t=S.symbols('k tau')
SF=[k,t,t-2,t-4,k*k-k*t+2*k+1,k-1,k+1,(k+5)*t-6*k+6,(5*k+1)*t+6*k-6,k-2,2*k-1,k-8,8*k-1,k-3,3*k-1,k-5,5*k-1,k+2,2*k+1,k+5,5*k+1]
for _ in range(ns+nt):
 start=r.p;key=r.u32();col={};nn=0
 for _ in range(r.u32()):
  w=r.u64();q=S.Rational(r.text());e=struct.unpack('<21q',r.get(168));N=0
  for _ in range(r.u32()):ex=r.u32();N+=S.Integer(r.text())*k**(ex&255)*t**(ex>>8);nn+=1
  col[w]=q*N*S.prod(f**v for f,v in zip(SF,e))
 costs[key]=r.p-start;cols[key]=col;NN[key]=nn
chosen=R['selected_source_keys'];assert chosen==[20,30,40]
assert R['predicted_pool_RAW_bytes_including_all_targets']==16+sum(costs[x]for x in chosen+[6000,6001,6002]);assert R['predicted_pool_NN_including_all_targets']==sum(NN[x]for x in chosen+[6000,6001,6002])
def rank(vectors,p):
 B={}
 for v in vectors:
  v=list(v)
  for pivot,b in B.items():
   q=v[pivot]
   if q:v=[(a-q*c)%p for a,c in zip(v,b)]
  nz=next((i for i,a in enumerate(v)if a),None)
  if nz is not None:B[nz]=[a*pow(v[nz],-1,p)%p for a in v]
 return len(B)
for p,kk,tt in [(1000000007,7,11),(1000000009,11,13)]:
 vectors=[[int(S.cancel(cols[key].get(w,0)).subs({k:kk,t:tt}))%p for w in [16,64,256]]for key in list(cols)]
 assert rank(vectors[:4],p)==rank(vectors,p)==3
zstd=base+'_root.bin.zst';Path(zstd).write_bytes(subprocess.check_output(['zstd','-q','-c'],input=raw));run(zstd,base+'_zstd',sha);Z=json.load(open(base+'_zstd.json'));assert Z['selected_source_keys']==chosen and Z['source_list_raw_sha256']==R['source_list_raw_sha256']
bad=raw[:32]+struct.pack('<I',3)+b'2/2'+raw[37:];p=base+'_noncanonical.gz';Path(p).write_bytes(gzip.compress(bad,mtime=0));q=run(p,base+'_noncanonical',hashlib.sha256(bad).hexdigest(),False);assert 'whole actual canonical input RAW'in q.stderr
bad=raw[:32]+struct.pack('<I',12)+b'1/1000000007'+raw[37:];p=base+'_unlucky.gz';Path(p).write_bytes(gzip.compress(bad,mtime=0));q=run(p,base+'_unlucky',hashlib.sha256(bad).hexdigest(),False);assert 'unlucky QQ denominator'in q.stderr
Path('work/8117_weighted_source_selector_controls.json').write_text(json.dumps(dict(status='PASS_WEIGHTED_TWO_GF_SOURCE_SELECTOR_INDEPENDENT_PLAIN_MOD_RANK_RAW_COLUMN_BYTE_AND_NN_COUNTS_GZIP_ZSTD_AND_NEGATIVES',selected_source_keys=chosen,independent_two_point_source_and_target_augmented_ranks=[3,3],independent_full_pool_RAW_byte_and_NN_count=True,gzip_zstd_all_RAW_and_selection_identical=True,noncanonical_input_rejected=True,unlucky_QQ_denominator_rejected_without_rank_claim=True,finite_field_samples_used_only_for_candidate_selection=True,large_actual_source_selection_not_yet_run=True),indent=2)+'\n');print('WEIGHTED_GF_SOURCE_SELECTION_CONTROLS_PASS')
