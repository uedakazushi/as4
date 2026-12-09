from pathlib import Path
import json,time,subprocess,struct
from flint import fmpq
start=time.monotonic();A=[[4,12,0,36,4],[0,6,18,6,12],[30,0,10,30,30],[54,164,62,458,94],[15,-3,-4,12,9]]
def write(path,negative=False):
 cols=[list(c)for c in A]
 if negative:cols[3][4]+=1
 with Path(path).open('wb')as f:
  f.write(struct.pack('<IIII',0x41533447,3,5,2));f.write(struct.pack('<IIIII',0,1,2,3000,3001));f.write(struct.pack('<QQQ',0,1,2))
  for col in cols:
   nz=[(r,c)for r,c in enumerate(col)if c];f.write(struct.pack('<I',len(nz)))
   for r,c in nz:
    ss=str(c).encode();f.write(struct.pack('<QIII',r,1,0,len(ss)));f.write(ss)
write('work/6150_tiny_constant_positive.bin');write('work/6150_tiny_constant_negative.bin',True)
def run(args,path):
 with Path(path).open('w')as f:return subprocess.run(args,stdout=f,stderr=subprocess.STDOUT).returncode
assert run(['work/6149_constant_matrix_reconstruct','work/6150_tiny_constant_positive.bin','work/6150_tiny_constant_proposal.txt','work/6150_tiny_constant_proposal.json','8'],'work/6150_tiny_constant_reconstruction.txt')==0
expected=[fmpq(12),fmpq(10,3),fmpq(1,5),fmpq(0),fmpq(-1,2),fmpq(1,2)];lines=Path('work/6150_tiny_constant_proposal.txt').read_text().splitlines();assert len(lines)==6
for text,q in zip(lines,expected):
 n,d=text.rstrip(';')[1:-1].split(')/(');assert fmpq(int(n),int(d))==q
assert run(['work/6099_curve_exact_integer_rows','work/6150_tiny_constant_positive.bin','work/6150_tiny_constant_proposal.txt','work/6150_constant_positive','2'],'work/6150_constant_positive.txt')==0
assert run(['work/6099_curve_exact_integer_rows','work/6150_tiny_constant_negative.bin','work/6150_tiny_constant_proposal.txt','work/6150_constant_negative','2'],'work/6150_constant_negative.txt')!=0
assert'ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target=0 row=4'in Path('work/6150_constant_negative.txt').read_text()
report={'status':'PASS_CONSTANT_CRT_KNOWN_SIX_RATIONALS_ZERO_AND_FRACTIONS_ALL5_NATIVE_ROWS_AND_UNSELECTED_TARGET_NEGATIVE','known_rationals':list(map(str,expected)),'proposal':json.load(open('work/6150_tiny_constant_proposal.json')),'seconds':time.monotonic()-start};Path('work/6150_constant_matrix_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
