from pathlib import Path
from flint import nmod_mat
import json,gzip,hashlib,struct,sys,time
start=time.monotonic();degree=int(sys.argv[1]);assert degree in [1,2,3,4];M=json.load(open('work/7505_exact_lazy259_fifteen_point_rowspace_binding.json'));file=M['rowspace_file'];assert hashlib.file_digest(open(file,'rb'),'sha256').hexdigest()==M['compressed_sha256'];raw=gzip.open(file,'rb').read();assert hashlib.sha256(raw).hexdigest()==M['raw_sha256'];at=0

def read(fmt):
 global at
 n=struct.calcsize(fmt);v=struct.unpack_from(fmt,raw,at);at+=n;return v
magic,version,P,np,nw=read('<5I');assert(magic,version,P,np,nw)==(0x4153344b,1,M['prime'],15,259);words=list(read('<'+'Q'*nw));assert words==M['word_rows'];monos=[(a,d-a)for d in range(degree+1)for a in range(d+1)];nm=len(monos);nv=nw*nm;blocks=[]
for case in M['points']:
 K,T,rank=read('<3I');assert(K,T,rank)==(case['kappa'],case['tau'],case['augmented_rank']);mv=[pow(K,a,P)*pow(T,b,P)%P for a,b in monos]
 for i in range(rank):
  row=read('<'+'I'*nw);blocks.append([v*m%P for v in row for m in mv])
assert at==len(raw);A=nmod_mat(blocks,P);print('BEGIN_LAZY259_BOUNDED_POINT_NULLSPACE',degree,A.nrows(),nv,flush=True);N,dim=A.nullspace();report=dict(status='EXACT_LAZY259_FINITE_POINT_NECESSARY_BOUNDED_COVECTOR_CONSTRAINTS',degree=degree,prime=P,variables=nv,word_rows=words,monomials=monos,constraint_rows=A.nrows(),rank=nv-dim,nullity=dim,complete_modular_kernel=[[[i,int(N[i,j])]for i in range(nv)if N[i,j]]for j in range(dim)],input_finite_point_rowspace_binding='work/7505_exact_lazy259_fifteen_point_rowspace_binding.json',exact_lazy_expression_sha256=M['exact_lazy_expression_sha256'],all_QQ_point_denominators_admissible=True,seconds=time.monotonic()-start,scope='Necessary constraints only. Zero nullity rules out the bounded global QQ polynomial row-covector space by rational rank specialization. Positive finite-field kernels are not global identities. No source/target membership or classification claim.');out=Path(f'/tmp/as4-research/7506_lazy259_degree{degree}_point_constraints.json');out.write_text(json.dumps(report,indent=2)+'\n');link=Path('work')/out.name;assert not link.exists()and not link.is_symlink();link.symlink_to(out);print('LAZY259_POINT_NECESSARY_KERNEL',degree,dim,report['seconds'],flush=True)
