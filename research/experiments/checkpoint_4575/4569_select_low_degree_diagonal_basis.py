from pathlib import Path
import json,gzip,math,struct,time
from flint import fmpq,nmod_mat
st=time.monotonic();D=json.loads(gzip.decompress(Path('work/4563_literal_witness_metadata.json.gz').read_bytes()));old=D['profiles'][1];p=old['prime'];at=old['point'];rows=D['row_keys'];Z=[]
def score(k):
 col=D['columns'][str(k)];return(max((len(cs)-1 for cs in col.values()),default=0),sum(len(cs)for cs in col.values()),k)
keys=sorted((k for k in D['source_keys']if D['columns'][str(k)]),key=score)
def ev(cs):
 z=0
 for c in reversed(cs):
  v=fmpq(c);z=(z*at+int(v.numerator)*pow(int(v.denominator),-1,p))%p
 return z
M=nmod_mat([[ev(D['columns'][str(k)].get(str(r),[]))for k in keys]for r in rows],p);R,rank=M.rref();assert rank==78;ids=[next(j for j in range(M.ncols())if R[i,j])for i in range(rank)];basis=[keys[j]for j in ids];B=nmod_mat([[M[i,j]for j in ids]for i in range(len(rows))],p);E,rr=B.transpose().rref();rids=[next(j for j in range(E.ncols())if E[i,j])for i in range(rr)];assert rr==rank;det=int(nmod_mat([[B[i,j]for j in range(rank)]for i in rids],p).det());assert det;new=dict(old,source_basis_keys=basis,minor_row_keys=[rows[i]for i in rids],minor_determinant=det);D['profiles'].append(new);D['chosen_square_profile_index']=len(D['profiles'])-1;scales=[];rmap={r:i for i,r in enumerate(new['minor_row_keys'])}
with open('work/4569_polynomial_square.bin','wb')as f:
 f.write(struct.pack('<IIII',0x4153344b,78,78,3))
 for key in basis+D['target_keys']:
  col={int(r):[fmpq(c)for c in cs]for r,cs in D['columns'][str(key)].items()};scale=math.lcm(*(int(c.denominator)for cs in col.values()for c in cs));content=math.gcd(*(int(c*scale)for cs in col.values()for c in cs));scale=fmpq(scale,content);scales.append(str(scale));sel=[(r,cs)for r,cs in col.items()if r in rmap];f.write(struct.pack('<II',key,len(sel)))
  for r,cs in sel:
   ts=[(e,int(c*scale))for e,c in enumerate(cs)if c];f.write(struct.pack('<QI',rmap[r],len(ts)))
   for e,c in ts:
    b=str(c).encode();f.write(struct.pack('<II',e,len(b)));f.write(b)
D['chosen_square_column_scales']=scales;Path('work/4569_literal_witness_metadata.json.gz').write_bytes(gzip.compress(json.dumps(D).encode(),mtime=0));report={'status':'POSITIVE_GF_MINOR_LOW_DEGREE_BASIS_PROPOSAL','before_degree_bound':sum(score(k)[0]for k in old['source_basis_keys']),'after_degree_bound':sum(score(k)[0]for k in basis),'prime':p,'root':at,'determinant':det,'source_basis_keys':basis,'minor_row_keys':new['minor_row_keys'],'seconds':time.monotonic()-st};Path('work/4569_low_degree_basis.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items()if k not in ['source_basis_keys','minor_row_keys']},flush=True)
