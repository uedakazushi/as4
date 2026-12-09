from pathlib import Path
from fractions import Fraction as F
import struct,subprocess,json,gzip,hashlib
prefix='work/6167_gaussian_controls'
cols=[[(60,60),(120,-60),(180,0)],[(120,0),(60,-60),(0,120)],[(-70,110),(70,80),(30,-20)],[(72,-30),(21,-51),(30,72)]]
def write(path,C):
 with open(path,'wb')as f:
  f.write(struct.pack('<IIIIIIIIQQ',0x41533447,2,3,2,0,1,3000,3001,0,1))
  for col in C:
   nn=[(r,g)for r,g in enumerate(col)if any(g)];f.write(struct.pack('<I',len(nn)))
   for r,g in nn:
    ts=[(e,c)for e,c in enumerate(g)if c];f.write(struct.pack('<QI',r,len(ts)))
    for e,c in ts:
     s=str(c).encode();f.write(struct.pack('<II',e,len(s)));f.write(s)
def run(args,ok):
 r=subprocess.run(args,capture_output=True,text=True);print(r.stdout+r.stderr,flush=True);assert (r.returncode==0)==ok,(args,r.returncode);return r
write(prefix+'.bin',cols)
run(['work/6166_gaussian_constant_reconstruct',prefix+'.bin',prefix+'.proposal.txt',prefix+'.reconstruction.json'],True)
got=[tuple(map(F,line.split()))for line in Path(prefix+'.proposal.txt').read_text().splitlines()]
assert got==[(F(1,2),F(1,3)),(F(-2,3),F(1,2)),(F(0),F(0)),(F(3,5),F(-1,4))],got
run(['work/6168_gaussian_integer_all_rows',prefix+'.bin',prefix+'.proposal.txt',prefix+'.positive'],True)
bad=[c[:]for c in cols];bad[2][2]=(30,-19);write(prefix+'.negative.bin',bad)
r=run(['work/6168_gaussian_integer_all_rows',prefix+'.negative.bin',prefix+'.proposal.txt',prefix+'.negative'],False)
assert 'target=0 row=2'in r.stderr and 'imag=-6'in r.stderr,r.stderr
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha(prefix+'.positive.target0.literal.json.gz')==sha(prefix+'.negative.target0.literal.json.gz')
report={'status':'PASS_KNOWN_GAUSSIAN_FRACTIONS_BOTH_EMBEDDINGS_RECONSTRUCTION_ALL_ROWS_AND_UNSELECTED_IMAGINARY_NEGATIVE','known_exact_solutions':[[str(a),str(b)]for a,b in got],'same_precheck_literal_sha256':sha(prefix+'.positive.target0.literal.json.gz'),'scope':'External known fixture only; not actual candidate source proof.'}
Path(prefix+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
