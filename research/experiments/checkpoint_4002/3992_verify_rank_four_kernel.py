from pathlib import Path
import json,gzip,time,functools
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_poly,nmod_mat
s=Path('work/3983_fractionfree_source_check.py').read_text();s=s[:s.index('for j in indices:')];exec(compile(s,'exact_reduced_input','exec'));start=time.monotonic();rr=[]
for ss in Path('work/3989_reconstructed_rank_four_kernel.txt').read_text().splitlines():
 ss=ss.strip().rstrip(';')
 if ')/('in ss:
  a,b=ss.split(')/(',1);n=fmpq_mpoly(a[1:],C);d=fmpq_mpoly(b[:-1],C)
 else:n=fmpq_mpoly(ss,C);d=C.constant(1)
 rr.append((n,d))
assert len(rr)==192;ee=lcd(rr);ZZ=[[sum((lift(n*(ee//d))*h**k for k,(n,d)in enumerate(rr[(i*8+j)*6:(i*8+j+1)*6])),K.constant(0))for j in range(8)]for i in range(4)];E=lift(ee);setup=json.loads(Path('work/3988_kernel_setup.json').read_text());R=setup['pivot_four'];J=setup['complement_eight'];cc=[fmpq_mpoly(co,C)for co in setup['C_coefficients']];CC=[[K.constant(0)]*12 for _ in range(12)]
for k,(i,j)in enumerate(__import__('itertools').combinations(range(12),2)):
 q=sum((lift(co)*nn for co,nn in zip(cc[9*k:9*k+9],NN)),K.constant(0));CC[i][j]=q;CC[j][i]=-q
print('EXACT_KERNEL_INPUT_READY','maxZterms',max(len(z)for row in ZZ for z in row),'denlen',len(ee),'seconds',time.monotonic()-start,flush=True)
for i in range(12):
 for j in range(8):
  z=CC[i][J[j]]*E+sum((CC[i][R[k]]*ZZ[k][j]for k in range(4)),K.constant(0));quot,rem=divmod(z,F);assert not rem,('kernel identity',i,j)
 print('EXACT_KERNEL_ROW_PASS',i,time.monotonic()-start,flush=True)
p=1009;pt=[2,3,7]
def ev(a):
 v=0
 for ex,c in a.to_dict().items():
  z=int(c.numerator)*pow(int(c.denominator),-1,p)%p
  for k,n in enumerate(ex):z=z*pow(pt[k],int(n),p)%p
  v=(v+z)%p
 return v
for n,d in A+rr:assert ev(d)
aa=[ev(n)*pow(ev(d),-1,p)%p for n,d in A];ff=nmod_poly(aa[:6]+[1],p);AI=[nmod_poly(aa[6+6*i:12+6*i],p)for i in range(8)]+[nmod_poly([1],p)];Cg=[[nmod_poly([],p)]*12 for _ in range(12)]
for k,(i,j)in enumerate(__import__('itertools').combinations(range(12),2)):
 z=sum((ev(co)*a for co,a in zip(cc[9*k:9*k+9],AI)),nmod_poly([],p))%ff;Cg[i][j]=z;Cg[j][i]=-z
mat=nmod_mat(24,24,p)
for i in range(4):
 for j in range(4):
  for k in range(6):
   z=Cg[R[i]][R[j]]*nmod_poly([0]*k+[1],p)%ff
   for l in range(6):mat[6*i+l,6*j+k]=int(z[l])
det=int(mat.det());assert det;rep={'status':'PASS_EXACT_QQ_REDUCED_C_RANK_FOUR','scope':'96 literal QQ[h,x,y,t] kernel identities moduloFnum; identity complement8 givesrank<=4, positive24x24norm minor proves4blockunit overQQ(x,y,t)[h]/F6. No modularzero inference.','pivot_four':R,'identity_complement_eight':J,'unit_norm_minor_prime':p,'unit_norm_minor_point':pt,'nonzero_unit_norm_minor_determinant':det,'seconds':time.monotonic()-start};Path('work/3992_exact_rank_four_report.json').write_text(json.dumps(rep,indent=2)+'\n');Path('work/3992_parsed_kernel_functions.json.gz').write_bytes(gzip.compress(json.dumps({'functions':[[str(n),str(d)]for n,d in rr],'common_denominator':str(ee)}).encode(),mtime=0));print(rep,flush=True)
