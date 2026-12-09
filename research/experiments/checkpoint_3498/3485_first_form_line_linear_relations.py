import json,gzip,time
from pathlib import Path
from flint import nmod_mat
p=1009;D=json.loads(gzip.decompress(Path('work/3475_canonical_Newton_1009_128_2_3.json.gz').read_bytes()));G=D['trace_polynomial_coefficients'];st=time.monotonic()
for d in range(5):
 M=nmod_mat(12*(49+d),12*(d+1),p)
 for j,row in enumerate(G):
  for k,co in enumerate(row):
   for a,c in enumerate(co):
    for b in range(d+1):M[k*(49+d)+a+b,j*(d+1)+b]=c
 K,n=M.nullspace();print('LINE_LINEAR_RELATIONS_DEGREE',d,'nullity',n,'sec',time.monotonic()-st,flush=True)
 if n:
  Path('work/3485_linear_relations_degree'+str(d)+'.json').write_text(json.dumps({'prime':p,'degree':d,'nullity':n,'basis':[[[int(K[j*(d+1)+b,i])for b in range(d+1)]for j in range(12)]for i in range(n)]})+'\n')
 if n>=3:break
