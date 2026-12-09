import sys,json,itertools
sys.path.insert(0,'code')
from pathlib import Path
ns={};exec(Path('work/2209_curve_native_filtration.py').read_text().split('result=certify')[0],ns);globals().update(ns)
w=list(WW);rows=[[K0(w[64*i+j])for j in range(64)]for i in range(4)]
cols=[]
for j in range(64):
 vec=[rows[i][j]for i in range(4)]
 if not any(vec):continue
 if any(all(vec[i]==other[i]for i in range(4))or all(vec[i]==-other[i]for i in range(4))for _,other in cols):continue
 cols.append((j,vec))
cols.sort(key=lambda xx:sum(len(v.real.to_dict())+len(v.imag.to_dict())for v in xx[1]));print('DISTINCT_NONZERO_COLS',len(cols),[x[0]for x in cols],flush=True)
perms=list(itertools.permutations(range(4)))
def sign(pp):return(-1)**sum(pp[i]>pp[j]for i in range(4)for j in range(i+1,4))
for n,choose in enumerate(itertools.combinations(cols,4)):
 inds=[x[0]for x in choose];mat=[x[1]for x in choose];dd=sum((sign(pp)*sprod([mat[j][pp[j]]for j in range(4)])for pp in perms),K0.zero) if False else K0.zero
 for pp in perms:
  co=K0(sign(pp))
  for j in range(4):co*=mat[j][pp[j]]
  dd+=co
 if dd and allowed(dd.real*dd.real+dd.imag*dd.imag):
  print('FOUND_OUTER_UNIT_MINOR',inds,'DET',s.factor(K0.to_sympy(dd)),flush=True);Path('work/2210_curve_outer_unit_minor.json').write_text(json.dumps({'rows':[0,1,2,3],'cols':inds,'determinant':str(s.factor(K0.to_sympy(dd)))},indent=2)+'\n');break
 if n%1000==0:print('SEARCHED',n,flush=True)
else:print('NO_SINGLE_UNIT_MINOR_FOUND',flush=True)
