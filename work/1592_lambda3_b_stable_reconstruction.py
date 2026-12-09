import json,re,time,sympy as s
from pathlib import Path
from sympy.polys.rings import ring
q,t,a,b,c=s.symbols('q s a b c');prime=469762049;ii=19610091;K=s.GF(prime).frac_field(q,t);R,*_=ring([a,b,c],K);loc={str(x):x for x in(q,t,a,b,c)};text=Path('work/1591_lambda3_b_stable_point_field.out').read_text();gs=[R.from_expr(s.sympify(line.split('=',1)[1].replace('^','**'),locals=loc))for line in text.splitlines()if re.match(r'G\[\d+\]=',line)];out=[]
def gaussian(val):
 val=int(val)%prime
 if not val:return s.Integer(0)
 M=s.Matrix([[prime,0,0],[-ii,1,0],[val,0,1]]).lll();choices=[]
 for x,y,d in M.tolist():
  if d and (int(x)+ii*int(y)-val*int(d))%prime==0:choices.append((max(abs(x),abs(y),abs(d)),s.Rational(x,d)+s.I*s.Rational(y,d)))
 assert choices;return min(choices,key=lambda x:x[0])[1]
def lift(pp):
 co=pp.LC;inv=K.domain.exquo(K.domain.one,co);expr=0;rows=[]
 for mon,coef in pp.terms():
  value=gaussian(coef*inv);expr+=value*q**mon[0]*t**mon[1];rows.append((str(value),mon))
 return s.expand(expr),rows
for index,g in enumerate(gs):
 print('SOURCE_SHAPE',index,list(g.monoms()),flush=True)
 coefficients={}
 for mon,co in g.terms():
  num,ns=lift(co.numer);den,ds=lift(co.denom)
  # Each polynomial normalization changes its scalar; recover that scalar ratio.
  ratio=gaussian(co.numer.LC/co.denom.LC)
  value=s.factor(ratio*num/den);coefficients[str(mon)]=s.sstr(value)
  print('COEFFICIENT',mon,'NUM_TERMS',len(ns),'DEN_TERMS',len(ds),'HEIGHTS',max([len(x[0])for x in ns+ds],default=0),'VALUE',str(value)[:1500],flush=True)
 out.append(coefficients)
Path('work/1592_lambda3_b_stable_reconstruction_report.json').write_text(json.dumps({'scope':'ModularGaussianLLLguessesonly;everycoefficientandidentityMUSTbecheckedoverQQ(i)(q,s).','polynomials':out},indent=2)+'\n')
