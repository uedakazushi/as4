"""Exploratory input generator; run from repository root. Not a verifier."""
import pickle,json,sympy as s
from pathlib import Path
from itertools import product
from sympy.polys.matrices import DomainMatrix
data=json.loads(Path(__file__).with_name('quantum_membership_candidate.json').read_text());p=s.symbols('p');M=s.Matrix([[s.sympify(e) for e in row] for row in data['cleared_module_rows']]);L=s.Matrix([[s.sympify(e) for e in row] for row in data['cleared_target_rows']]);sel=data['selection'];deg=sel['coefficient_degree'];mons=sel['monomials'];pcols=sel['columns'];x,y,v=s.symbols('x y v')
def terms(e):return s.Poly(e,x,y,v,domain=s.QQ_I.poly_ring(p)).as_dict()
mt=[[terms(e) for e in row] for row in M.tolist()];lt=[[terms(e) for e in row] for row in L.tolist()];cols=[]
for row in mt:
 for mon in mons:cols.append({(comp,tuple(m+n for m,n in zip(mm,mon))):co for comp,f in enumerate(row) for mm,co in f.items()})
target=[{(comp,mm):co for comp,f in enumerate(row) for mm,co in f.items()} for row in lt];labels=sorted(set().union(*(set(f) for f in cols+target)));A=[[cols[j].get(k,s.S.Zero) for j in pcols] for k in labels];B=[[f.get(k,s.S.Zero) for f in target] for k in labels]
def mod(e):
 q=s.QQ_I.from_sympy(s.expand(e.subs(p,2)));return (int(q.x.numerator)*pow(int(q.x.denominator)%101,-1,101)+10*int(q.y.numerator)*pow(int(q.y.denominator)%101,-1,101))%101
D=DomainMatrix.from_list([[mod(e) for e in row] for row in A],s.GF(101));_,rrows=D.transpose().rref();assert len(rrows)==len(pcols)
A=[A[i] for i in rrows];B=[B[i] for i in rrows];n=len(pcols);print('complex square size',n,flush=True)
real=[];imag=[];br=[];bi=[]
for row,tar in zip(A,B):
 arrays=[];den=1
 for e in row+tar:
  pp=s.Poly(e,p,domain=s.QQ_I);rr={};ii={}
  for (j,),co in pp.terms():
   re,im=co.as_real_imag();rr[j]=re;ii[j]=im;den=s.ilcm(den,s.denom(re),s.denom(im))
  arrays.append((rr,ii))
 def cv(d):return [int(den*d.get(k,0)) for k in range(max(d,default=0)+1)]
 real.append([cv(z[0]) for z in arrays[:n]]);imag.append([cv(z[1]) for z in arrays[:n]]);br.append([cv(z[0]) for z in arrays[n:]]);bi.append([cv(z[1]) for z in arrays[n:]])
def line(cs):
 while cs and cs[-1]==0:cs=cs[:-1]
 return str(len(cs))+'  '+' '.join(map(str,cs))+'\n'
with open('work/rank33_module_flint_input.txt','w') as f:
 f.write(str(2*n)+' 6\n')
 for i in range(2*n):
  for j in range(2*n):
   cs=real[i//2][j//2] if i%2==j%2 else imag[i//2][j//2]
   if i%2==0 and j%2==1:cs=[-q for q in cs]
   f.write(line(cs))
 for i in range(2*n):
  for j in range(6):f.write(line((br if i%2==0 else bi)[i//2][j]))
pickle.dump((p,deg,labels,mons,pcols,rrows),open('work/rank33_module_flint_indices.pkl','wb'));print('input written',flush=True)
