import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from sympy.polys.matrices import DomainMatrix
field=s.QQ_I;a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c-a*b,a*d-a*b,b*c-a*b,b*d+a*b,c*d]),*K);B=s.Matrix(json.load(open('work/283_five_minus_point.json'))['B']);w=s.Matrix(list(Z*B*Z.T));assert cyclic(w,s.I).applyfunc(s.expand)==s.zeros(256,1)
def basis(M):
 if M.rows==0:return M
 piv=DomainMatrix.from_Matrix(M.T).convert_to(field).rref()[1];return M[list(piv),:]
def kernel(M):return DomainMatrix.from_Matrix(M).convert_to(field).nullspace().to_Matrix().T
coord={0:s.ones(1)};words={0:[0]};dims=[1]
for n in range(1,5):
 M=s.Matrix(4**n,4**(4-n),list(w));rows=DomainMatrix.from_Matrix(M.T).convert_to(field).rref()[1];cols=DomainMatrix.from_Matrix(M[list(rows),:]).convert_to(field).rref()[1];C=(M[:,cols]*M.extract(rows,cols).inv()).applyfunc(s.expand);assert (C*M[list(rows),:]-M).applyfunc(s.expand)==s.zeros(*M.shape);coord[n]=C;words[n]=list(rows);dims.append(len(rows))
print('dimensions',dims,flush=True);assert dims==[1,4,6,4,1]
ideals={}
for mask in range(16):
 ideals[mask]={0:s.zeros(0,1)}
 for n in range(1,5):
  rows=[4*word+j for word in words[n-1]for j in range(4)if mask>>j&1];ideals[mask][n]=basis(coord[n][rows,:])if rows else s.zeros(0,dims[n])
steps={}
for mask in range(1,16):
 choices=[]
 for j in range(4):
  if not mask>>j&1:continue
  J=mask^(1<<j);eqs={}
  for n in range(4):eqs[n]=(coord[n+1][[4*word+j for word in words[n]],:]*kernel(ideals[J][n+1])).applyfunc(s.expand)
  for target in range(1,16):
   valid=True
   for n in range(4):
    E=eqs[n];rank=len(DomainMatrix.from_Matrix(E).convert_to(field).rref()[1]);T=ideals[target][n]
    if T.rows!=dims[n]-rank or (T*E).applyfunc(s.expand)!=s.zeros(T.rows,E.cols):valid=False;break
   if valid and ideals[target][4].rows==1:choices.append((J,j,target))
 steps[mask]=choices
allowed=set(range(16))
while True:
 smaller={0}|{mask for mask in allowed if mask and any(j in allowed and k in allowed for j,_,k in steps[mask])}
 if smaller==allowed:break
 allowed=smaller
print('allowed',sorted(allowed),flush=True)
for mask in sorted(allowed):
 if mask:print(mask,[q for q in steps[mask]if q[0]in allowed and q[2]in allowed],flush=True)
Path('work/283_five_minus_filtration.json').write_text(json.dumps({'dimensions':dims,'basis_words':words,'coordinates':{n:C.tolist()for n,C in coord.items()},'steps':steps,'allowed':sorted(allowed)},indent=2,default=str)+'\n')
