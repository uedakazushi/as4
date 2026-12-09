import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
from exact_multivariate_hilbert import hilbert
from exact_gaussian_hilbert import GaussianField
rec=json.loads(Path('work/327_N3_c_101_pf.json').read_text());xx=s.symbols('xi:10');y,z=s.symbols('y z');sub={xx[9]:0,xx[7]:-5,xx[6]:0,xx[4]:0,xx[2]:-s.Rational(19,3)*y,xx[1]:-s.Rational(2,3),xx[8]:1,xx[3]:y,xx[5]:z,xx[0]:(26*z-34*y*y)/3};Z=s.Matrix.hstack(*[tensor_quad(s.sympify(v))for v in rec['U']],*K);F=(Z*s.diag(*([1]*5+[s.I]*6))*s.Matrix(rec['Cr'])).subs(sub,simultaneous=True).applyfunc(s.expand);print('PF',[v for v in rec['pfaffians']if s.expand(s.sympify(v).subs(sub,simultaneous=True))!=0],flush=True);print('H',[s.factor(s.sympify(v).subs(sub,simultaneous=True))for v in rec['H']],flush=True);field=GaussianField([y,z]);rels=[[(k//4,k%4,field.from_sympy(v))for k,v in enumerate(F[:,j])if v!=0]for j in range(11)];dims,report=hilbert(rels,field,5);print('DIM',dims,flush=True);R=F.T.rref()[0][:6,:];print('REL')
for j in range(6):print([(str('abcd'[k//4])+str('abcd'[k%4]),str(s.factor(v)))for k,v in enumerate(R[j,:])if v!=0],flush=True)
Path('work/330_c101_family.json').write_text(json.dumps({'sub':{str(k):str(v)for k,v in sub.items()},'F':[[str(v)for v in row]for row in F.tolist()],'dims':dims,'report':report,'R':[[str(v)for v in row]for row in R.T.tolist()]},indent=2)+'\n')
