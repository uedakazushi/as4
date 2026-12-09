import sys,json,random,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
q,t,X=s.symbols('q s X');K=GaussianMultivariateFunctionField(q,t);A=s.QQ_I.frac_field(q,t);rng=random.Random(1597);values=[]
for k in range(12):
 n=sum(s.Integer(rng.randrange(-3,4))*q**a*t**b+s.I*s.Integer(rng.randrange(-2,3))*q**b*t**a for a,b in[(0,0),(1,0),(0,1)]);d=1+q*q+t*t+s.I*rng.randrange(1,4);expr=s.cancel(n/d);values.append((K.from_sympy(expr),A.from_sympy(expr)))
checks=0
for k in range(12):
 a,aa=values[k];b,bb=values[(k+5)%12]
 for v,expected in[(a+b,aa+bb),(a-b,aa-bb),(a*b,aa*bb),(a/b,aa/bb),(a**3,aa**3)]:
  assert not(A.from_sympy(K.to_sympy(v))-expected);checks+=1
print('BASE_NATIVE_GAUSSIAN_CONTROLS_PASS',checks,flush=True)
L=K.from_sympy(q*q+t);LL=A.from_sympy(q*q+t);F=NativeQuadraticFunctionField(K,L);xx=F.generator;assert not(xx*xx-F(L))
for k in range(5):
 av,aa=values[k];bv,bb=values[k+1];cv,cc=values[k+2];dv,dd=values[k+3]
 left=F(av)+xx*F(bv);right=F(cv)+xx*F(dv);den=cc*cc-LL*dd*dd
 for value,expected in[(left+right,(aa+cc,bb+dd)),(left*right,(aa*cc+LL*bb*dd,aa*dd+bb*cc)),(left/right,((aa*cc-LL*bb*dd)/den,(bb*cc-aa*dd)/den)),(left.conjugate(),(aa,-bb))]:
  assert not(A.from_sympy(K.to_sympy(value.a))-expected[0]);assert not(A.from_sympy(K.to_sympy(value.b))-expected[1]);checks+=1
 print('QUADRATIC_NATIVE_CONTROLS_PASS',k,checks,flush=True)
Path('work/1597_native_gaussian_multivariate_controls_report.json').write_text(json.dumps({'status':'PASS','independent_SymPy_fraction_field_and_quotient_controls':checks,'scope':'Arithmeticonly;nogeometricorregularityclaim.'},indent=2)+'\n');print('NATIVE_GAUSSIAN_MULTIVARIATE_CONTROLS_PASS',checks,flush=True)
