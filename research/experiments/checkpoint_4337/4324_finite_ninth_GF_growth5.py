from pathlib import Path
import json,itertools,time
from flint import fmpq,nmod_mat
D=json.load(open('work/4318_B_finite_ninth_exact_growth.json'));p=1009;im=469;begin=time.monotonic()
def ev(q):
 a=fmpq(q);return int(a.numerator)*pow(int(a.denominator),-1,p)%p
W=[(ev(a)+im*ev(b))%p for a,b in D['constant_tensor']];cols=D['selected_relation_columns'];rels=[[W[16*i+j]for i in range(16)]for j in cols];degree=5;nrows=4**degree;nsources=(degree-1)*4**(degree-2)*6;rows=[[0]*nsources for _ in range(nrows)];idx=0
for cut in range(degree-1):
 for left in itertools.product(range(4),repeat=cut):
  for right in itertools.product(range(4),repeat=degree-cut-2):
   for rel in rels:
    for i,j in itertools.product(range(4),repeat=2):
     word=left+(i,j)+right;row=0
     for c in word:row=4*row+c
     rows[row][idx]=rel[4*i+j]
    idx+=1
assert idx==nsources;rank=nmod_mat(rows,p).rank();out={'status':'GF_PROPOSAL_ONLY','degree':degree,'prime':p,'rank':rank,'quotient_dimension':nrows-rank,'seconds':time.monotonic()-begin};Path('work/4324_finite_ninth_GF_growth5.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
