from pathlib import Path
ns={};exec(Path('work/2151_main10_filtration_search.py').read_text().split('edges={')[0],ns);globals().update(ns);missing=[]
def idealspace(S):
 I={0:DM.zeros((0,1),K)}
 for n in range(1,5):
  rr=[]
  for word in words[n-1]:
   for g in S.to_list():
    row=[K.zero]*dims[n]
    for l,co in enumerate(g):
     if co:
      raw=coord[n].extract([4*word+l],list(range(dims[n]))).to_list()[0];row=[a+co*b for a,b in zip(row,raw)]
    rr.append(row)
  I[n]=rb(DM(rr,(len(rr),dims[n]),K)) if rr else DM.zeros((0,dims[n]),K)
 return I
for smaller,T in enumerate(subspaces):
 if T.shape[0]>1:continue
 for l,pp in enumerate(pointrows):
  S=rb(T.vstack(pp))
  if S.shape[0]!=T.shape[0]+1:continue
  equations=[];colons=[]
  for n in range(4):
   vv=[]
   for word in words[n]:
    row=[K.zero]*dims[n+1]
    for k,co in enumerate(pp.to_list()[0]):
     if co:
      raw=coord[n+1].extract([4*word+k],list(range(dims[n+1]))).to_list()[0];row=[a+co*b for a,b in zip(row,raw)]
    vv.append(row)
   eq=DM(vv,(len(vv),dims[n+1]),K)*ann[smaller,n+1];equations.append(eq);colons.append(rb(eq.transpose().nullspace()))
  C1=colons[1];target=lookup.get(key(C1))
  if target is not None:continue
  I=idealspace(C1);valid=all(I[n].shape[0]==colons[n].shape[0] and(I[n]*equations[n]).is_zero_matrix for n in range(4))and I[4].shape[0]==1
  rows=[[str(K.to_sympy(co)) for co in row] for row in C1.to_list()];record={'smaller':smaller,'point':l,'linear_colon':rows,'linearly_generated':valid};missing.append(record)
  if valid:print('VALID_MISSING_COLON',record,flush=True)
Path('work/2153_main10_colon_gaps.json').write_text(json.dumps(missing,indent=2)+'\n')
