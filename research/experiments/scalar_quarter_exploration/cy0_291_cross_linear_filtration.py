import sys,json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
src=json.load(open('work/291_cross_filtration.json'));coord={int(n):s.Matrix(C)for n,C in src['coordinates'].items()};words={int(n):v for n,v in src['basis_words'].items()};dims=src['dimensions'];field=s.QQ_I

def basis(M):
 if M.rows==0:return M
 piv=DomainMatrix.from_Matrix(M.T).convert_to(field).rref()[1];return M[list(piv),:]
def kernel(M):return DomainMatrix.from_Matrix(M).convert_to(field).nullspace().to_Matrix().T
def search(L):
 mul={(j,n):s.Matrix([[sum(L[j,k]*coord[n+1][4*word+k,c]for k in range(4))for c in range(dims[n+1])]for word in words[n]]) for j in range(4)for n in range(4)};ideals={}
 for mask in range(16):
  ideals[mask]={0:s.zeros(0,1)}
  for n in range(1,5):
   choices=[mul[j,n-1]for j in range(4)if mask>>j&1];ideals[mask][n]=basis(s.Matrix.vstack(*choices))if choices else s.zeros(0,dims[n])
 ann={(mask,n):kernel(ideals[mask][n])for mask in range(16)for n in range(1,5)};steps={}
 for mask in range(1,16):
  choices=[]
  for j in range(4):
   if not mask>>j&1:continue
   J=mask^(1<<j);eqs={n:(mul[j,n]*ann[J,n+1]).applyfunc(s.expand)for n in range(4)};ranks={n:len(DomainMatrix.from_Matrix(E).convert_to(field).rref()[1])for n,E in eqs.items()}
   for target in range(1,16):
    if all(ideals[target][n].rows==dims[n]-ranks[n]and (ideals[target][n]*eqs[n]).applyfunc(s.expand)==s.zeros(ideals[target][n].rows,eqs[n].cols)for n in range(4))and ideals[target][4].rows==1:choices.append((J,j,target))
  steps[mask]=choices
 allowed=set(range(16))
 while True:
  small={0}|{mask for mask in allowed if mask and any(j in allowed and k in allowed for j,_,k in steps[mask])}
  if small==allowed:break
  allowed=small
 return allowed,steps
out=[]
for pair in [[(1,1),(1,-1)],[(1,s.I),(1,-s.I)],[(1,1),(0,1)],[(1,s.I),(0,1)],[(1,2),(1,-2)],[(1,2*s.I),(1,-2*s.I)]]:
 L=s.diag(s.Matrix(pair),s.eye(2));allowed,steps=search(L);print(pair,'allowed',sorted(allowed),flush=True);out.append({'L':L.tolist(),'allowed':sorted(allowed),'steps':steps})
 if 15 in allowed:break
Path('work/291_cross_linear_filtration.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
