import json,itertools,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
src=json.load(open('work/284_six_line_filtration.json'));coords={int(k):s.Matrix(v)for k,v in src['coordinates'].items()};words={int(k):v for k,v in src['basis_words'].items()};dims=src['dimensions'];field=s.QQ_I

def basis(M):
 if M.rows==0:return s.zeros(0,M.cols)
 R,piv=DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(field).rref();return R.to_Matrix()[:len(piv),:]
def kernel(M):return DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(field).nullspace().to_Matrix().T
ideals=[];index={};steps=[];tested=set()
def add(S):
 S=basis(S);key=str(S)
 if key in index:return index[key]
 pieces={0:s.zeros(0,1)}
 for n in range(1,5):
  products=[sum((S[row,k]*coords[n][4*word+k,:]for k in range(4)),s.zeros(1,dims[n]))for word in words[n-1]for row in range(S.rows)];pieces[n]=basis(s.Matrix.vstack(*products))if products else s.zeros(0,dims[n])
 ident=len(ideals);ideals.append({'S':S,'pieces':pieces});index[key]=ident
 if S.rows>1:
  for row in range(S.rows):add(S[row,:])
 return ident
for mask in range(16):add(s.eye(4)[[k for k in range(4)if mask>>k&1],:])
while True:
 before=len(ideals)
 for I in range(before):
  for J in range(before):
   if (I,J)in tested:continue
   tested.add((I,J));SI,SJ=ideals[I]['S'],ideals[J]['S']
   if SI.rows!=SJ.rows+1 or (SJ*kernel(SI))!=s.zeros(SJ.rows,4-SI.rows):continue
   ell=next(SI[row,:]for row in range(SI.rows)if basis(SJ.col_join(SI[row,:])).rows==SI.rows);eqs={}
   for n in range(4):
    mul=s.Matrix.vstack(*[sum((ell[k]*coords[n+1][4*word+k,:]for k in range(4)),s.zeros(1,dims[n+1]))for word in words[n]]);eqs[n]=(mul*kernel(ideals[J]['pieces'][n+1])).applyfunc(s.expand)
   K1=basis(kernel(eqs[1].T).T);K=add(K1);valid=True
   for n in range(4):
    E=eqs[n];rk=len(DomainMatrix.from_Matrix(E).convert_to(field).rref()[1]);T=ideals[K]['pieces'][n]
    if T.rows!=dims[n]-rk or (T*E).applyfunc(s.expand)!=s.zeros(T.rows,E.cols):valid=False;break
   if valid and ideals[K]['pieces'][4].rows==1:steps.append({'I':I,'J':J,'K':K,'ell':list(ell)})
  if len(ideals)>180:break
 print('closure ideals',len(ideals),'valid steps',len(steps),flush=True)
 if len(ideals)==before or len(ideals)>180:break
allowed=set(range(len(ideals)))
while True:
 smaller={0}|{r['I']for r in steps if r['I']in allowed and r['J']in allowed and r['K']in allowed}
 if smaller==allowed:break
 allowed=smaller
print('allowed',sorted(allowed),'full',15 in allowed,flush=True)
chosen={}
def select(I):
 if I==0 or I in chosen:return
 r=next(r for r in steps if r['I']==I and r['J']in allowed and r['K']in allowed);chosen[I]=r;select(r['J']);select(r['K'])
if 15 in allowed:select(15)
for I,r in chosen.items():print('ideal',I,ideals[I]['S'].tolist(),'step',r,flush=True)
Path('work/284_six_colon_basisline_closure.json').write_text(json.dumps({'cap_reached':len(ideals)>180,'ideals':[{'id':k,'basis':v['S'].tolist(),'dimensions':[v['pieces'][n].rows for n in range(5)]}for k,v in enumerate(ideals)],'steps':steps,'allowed':sorted(allowed),'chosen':chosen},indent=2,default=str)+'\n')
