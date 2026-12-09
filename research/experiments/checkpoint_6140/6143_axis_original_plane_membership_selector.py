from pathlib import Path
import json,gzip,itertools,time,math,struct,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq,nmod_mat
start=time.monotonic();s=json.load(open('work/6141_axis_xzero_fibre.json'));ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12)));Z=ctx.gens();zero=ctx.constant(0);pc=fmpq_mpoly_ctx.get(('k','tau'));k=fmpq(-2);tau=fmpq(-1,2)
plane=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_simple_marked_plane_all_closed_exclusion_witness.json.gz','rt'))['plane12'];keys=[4,5,11];linears=[];indices=[]
for j,row in enumerate(plane):
 if j in keys:continue
 co=[]
 for entry in row:
  n=fmpq_mpoly(entry['n'],pc)(k,tau);d=fmpq_mpoly(entry['d'],pc)(k,tau);assert d;co.append(n/d)
 p=Z[j]-sum((a*Z[b]for a,b in zip(co,keys)),zero);assert p
 p*=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p/=math.gcd(*(abs(int(c))for c in p.to_dict().values()));linears.append(p);indices.append(j)
Q=[fmpq_mpoly(t,ctx)for t in s['quadrics']];Phi=[fmpq_mpoly(t,ctx)for t in s['original_Pf33']];P=fmpq_mpoly(s['P'],ctx);sources=[q*Z[i]*Z[j]for q in Q for i in range(12)for j in range(i,12)]+Phi;targets=[P*l for l in linears];assert len(sources)==1203 and len(targets)==9
def coeffs(p):
 out={}
 for ex,c in p.to_dict().items():assert sum(ex)==4 and c.denominator==1;out[sum(int(e)<<(4*j)for j,e in enumerate(ex))]=int(c)
 return out
C=list(map(coeffs,sources+targets));rows=sorted(set().union(*(set(c)for c in C)));prime=1009;V=[[c.get(r,0)%prime for r in rows]for c in C];sr=nmod_mat(V[:1203],prime).rank();ar=nmod_mat(V,prime).rank();report={'status':'FINITE_PRIME_AXIS_P_PLANE_ORIGINAL_DEGREE4_MEMBERSHIP_CONTROL_ONLY','source_rank':sr,'source_plus_all9_P_plane_targets_rank':ar,'all_rows':len(rows),'source_count':1203,'target_count':9,'prime':prime,'plane_nontrivial_coordinate_indices':indices,'linears':list(map(str,linears)),'scope':'Originalunconditional12frame Q15*all78quadraticmonomials+33originalPf, targetP*planeequations. No constructionL assumption. FiniteprimecontrolONLY; nativeconstantQQ sourcecertificates required.','seconds':time.monotonic()-start}
if sr==ar:
 order=sorted(range(1203),key=lambda j:(len(C[j]),j));R,rank=nmod_mat([[V[j][i]for j in order]for i in range(len(rows))],prime).rref();chosen=[order[next(j for j in range(1203)if R[i,j])]for i in range(rank)];RR,rr=nmod_mat([V[j]for j in chosen],prime).rref();assert rr==rank;minor=[rows[next(j for j in range(len(rows))if RR[i,j])]for i in range(rank)];out=Path('work/6143_axis_plane_basis.bin');allkeys=chosen+list(range(4000,4009))
 with out.open('wb')as f:
  f.write(struct.pack('<IIII',0x41533447,rank,len(rows),9));f.write(struct.pack('<'+'I'*len(allkeys),*allkeys));f.write(struct.pack('<'+'Q'*rank,*minor))
  for j in chosen+list(range(1203,1212)):
   col=C[j];f.write(struct.pack('<I',len(col)))
   for r,c in sorted(col.items()):
    ss=str(c).encode();f.write(struct.pack('<QIII',r,1,0,len(ss)));f.write(ss)
 report.update(source_indices=chosen,minor_rows=minor,binary_path=str(out),binary_sha256=hashlib.sha256(out.read_bytes()).hexdigest(),binary_bytes=out.stat().st_size)
Path('work/6143_axis_original_plane_membership_selector.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items()if k not in ['source_indices','minor_rows','linears']},flush=True)
