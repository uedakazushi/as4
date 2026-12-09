from pathlib import Path
import struct,json,subprocess,time
from flint import fmpz_poly,fmpq_mpoly_ctx,fmpq_mpoly
start=time.monotonic();k=fmpz_poly([0,1]);z=fmpz_poly([]);v=[[fmpz_poly([1]),k,z,k*k,fmpz_poly([1])],[z,fmpz_poly([1]),k,fmpz_poly([1]),fmpz_poly([2])],[k,z,fmpz_poly([1]),fmpz_poly([3]),k]]
factors=[(k-2)*(k+1),k+3,k*k+1];A=[[p*f for p in col]for col,f in zip(v,factors)]
N=[[k*k+3,7*k-1,k-1],[z,fmpz_poly([-3]),k+2]];D=[k-2,k+3,k*k+1]
B=[[sum((v[j][r]*((factors[j]*nn[j])//D[j])for j in range(3)),z)for r in range(5)]for nn in N]
def write(path,negative=False):
 columns=A+[list(c)for c in B]
 if negative:columns[3][4]+=1
 with Path(path).open('wb')as f:
  f.write(struct.pack('<IIII',0x41533447,3,5,2));f.write(struct.pack('<IIIII',0,1,2,3000,3001));f.write(struct.pack('<QQQ',0,1,2))
  for col in columns:
   nz=[(r,p)for r,p in enumerate(col)if p];f.write(struct.pack('<I',len(nz)))
   for r,p in nz:
    terms=[(e,str(int(c)).encode())for e,c in enumerate(p.coeffs())if c];f.write(struct.pack('<QI',r,len(terms)))
    for e,ss in terms:f.write(struct.pack('<II',e,len(ss)));f.write(ss)
write('work/6122_tiny_positive.bin');write('work/6122_tiny_negative.bin',True)
def run(args,log):
 with Path(log).open('w')as f:p=subprocess.run(args,stdout=f,stderr=subprocess.STDOUT)
 return p.returncode
assert run(['work/6121_native_univariate_reconstruct','work/6122_tiny_positive.bin','work/6122_tiny_proposal.txt','work/6122_tiny_proposal.json','17','8'],'work/6122_tiny_reconstruction.txt')==0
pc=fmpq_mpoly_ctx.get(('k',));kk=pc.gen(0);expected=[(kk*kk+3,kk-2),(7*kk-1,kk+3),(kk-1,kk*kk+1),(pc.constant(0),pc.constant(1)),(pc.constant(-3),kk+3),(kk+2,kk*kk+1)]
lines=Path('work/6122_tiny_proposal.txt').read_text().splitlines();assert len(lines)==6
for text,(n,d)in zip(lines,expected):
 a,b=text.rstrip(';')[1:-1].split(')/(');a=fmpq_mpoly(a,pc);b=fmpq_mpoly(b,pc);assert a*d==b*n
assert 'SKIP_SINGULAR_NODE'in Path('work/6122_tiny_reconstruction.txt').read_text()
assert run(['work/6099_curve_exact_integer_rows','work/6122_tiny_positive.bin','work/6122_tiny_proposal.txt','work/6122_positive','2'],'work/6122_positive.txt')==0
assert run(['work/6099_curve_exact_integer_rows','work/6122_tiny_negative.bin','work/6122_tiny_proposal.txt','work/6122_negative','2'],'work/6122_negative.txt')!=0
assert'ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target=0 row=4'in Path('work/6122_negative.txt').read_text()
report={'status':'PASS_KNOWN_RATIONALS_ZERO_FUNCTION_POLE_SKIP_CRT_INDEPENDENT_PRIME_POSITIVE_ALL5_AND_UNSELECTED_ROW_NEGATIVE','known_rational_functions_checked':6,'positive_all_rows':5,'negative_only_unselected_target_row':4,'proposal':json.load(open('work/6122_tiny_proposal.json')),'seconds':time.monotonic()-start}
Path('work/6122_native_univariate_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
