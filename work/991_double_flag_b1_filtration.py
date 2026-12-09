import sys;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
from verify_clifford_ore_repeated import modular_pivots
D=build_model(False,'double3_flag_b_eps1');u=s.Symbol('u');K=s.QQ_I.frac_field(u);vals={0:2*u,1:1,6:2*u,7:-1,9:1,10:s.Rational(1,2),11:1,12:s.Rational(1,2)};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])});w=list((D['frame']*C*D['frame'].T).applyfunc(s.expand));minors=[]
def reduced(M):return M.applyfunc(s.cancel)
def inv(M):return DomainMatrix.from_Matrix(M).convert_to(K).inv().to_Matrix()
def sample(M):
 def mod(v):
  n,d=s.cancel(v.subs(u,1)).as_numer_denom();return int(n.xreplace({s.I:4}))*pow(int(d.xreplace({s.I:4}))%17,-1,17)%17
 return M.applyfunc(mod)
def basis(M):
 if M.rows==0:return M,[]
 rows=modular_pivots(sample(M.T));B=M[rows,:];cols=modular_pivots(sample(B));assert len(rows)==len(cols)
 if not rows:assert reduced(M)==s.zeros(*M.shape);return B,cols
 det=s.factor(B[:,cols].det());minors.append(det);assert det!=0 and u not in det.free_symbols
 assert reduced(M-M[:,cols]*inv(B[:,cols])*B)==s.zeros(*M.shape)
 return B,cols
def ann(M):
 B,cols=basis(M);free=[j for j in range(M.cols)if j not in cols];N=s.zeros(M.cols,len(free));Bn=reduced(inv(B[:,cols])*B)if cols else B
 for j,c in enumerate(free):
  N[c,j]=1
  for k,p in enumerate(cols):N[p,j]=-Bn[k,c]
 return N
coords={0:s.ones(1,1)};words={0:[0]};dims=[1]
for n in range(1,5):
 M=s.Matrix(4**n,4**(4-n),w);B,cols=basis(M);rows=modular_pivots(sample(M.T));coords[n]=reduced(M[:,cols]*inv(B[:,cols]));words[n]=rows;dims.append(len(rows))
print('DIMS',dims,flush=True);assert dims==[1,4,6,4,1]
filtration={1:(0,0,1),3:(1,1,9),7:(3,2,7),9:(1,3,3),15:(7,3,15)};ideals={0:{n:s.zeros(0,dims[n])for n in range(5)}}
for mask in filtration:
 ideal={0:s.zeros(0,1)}
 for n in range(1,5):
  prod=[4*word+k for word in words[n-1]for k in range(4)if mask>>k&1];ideal[n]=basis(coords[n][prod,:])[0]
 ideals[mask]=ideal
for mask,(smaller,x,target)in filtration.items():
 for n in range(4):
  mul=coords[n+1][[4*word+x for word in words[n]],:];eq=reduced(mul*ann(ideals[smaller][n+1]));rank=basis(eq)[0].rows if eq.cols else 0
  assert ideals[target][n].rows==dims[n]-rank,(mask,n,'dimension',ideals[target][n].rows,dims[n]-rank)
  assert reduced(ideals[target][n]*eq)==s.zeros(ideals[target][n].rows,eq.cols),(mask,n,'containment')
 assert ideals[target][4].rows==1
 print('COLON_PASS',mask,flush=True)
print('MINORS',sorted(set(map(str,minors))),flush=True)
import json
Path('work/991_double_flag_b1_filtration_report.json').write_text(json.dumps({'dimensions':dims,'unit_minors':sorted(set(map(str,minors))),'ideal_dimensions':{mask:[I[n].rows for n in range(5)]for mask,I in ideals.items()},'uniformity':'All rank minors are nonzero constants in Q(i);all identities polynomial,allparameter values.'},indent=2)+'\n')
