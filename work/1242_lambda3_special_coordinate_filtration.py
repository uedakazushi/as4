import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from itertools import product
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
h=s.Symbol('h');v=s.symbols('v:15');odd=[v[j]for j in(2,3,4,5,7,8,9,10,13)];loc={str(x):x for x in v};loc['h']=h;lex=s.sympify('['+Path('work/1228_lambda3_QQ_low23_lex_basis.txt').read_text().replace('^','**')+']',locals=loc);D=build_model(False,'simple3_lambda3');rec=json.loads(Path('work/1223_lambda3_filtered_Schur_derivation_report.json').read_text());L=-s.Rational(1,74649600)+s.I*s.Rational(1,99532800)
def reduce2(expr):
 p=s.Poly(s.expand(expr),h,domain=s.QQ_I);rem=s.Poly(0,h,domain=s.QQ_I)
 for (degree,),co in p.terms():rem+=s.Poly(co*L**(degree//2)*h**(degree%2),h,domain=s.QQ_I)
 return s.expand(rem.as_expr())
su={v[0]:s.Integer(1),v[1]:s.Integer(2),v[6]:s.Integer(3)}
for var in odd:
 p=next(p for p in lex[1:]if p.has(var));co=s.diff(p,var);assert not co.free_symbols;value=reduce2(-(p-co*var)/co);assert s.expand(value).coeff(h,0)==0;su[var]=value
for name,pp in rec['high_solutions'].items():su[loc[name]]=reduce2(s.sympify(pp,locals=loc).subs(su,simultaneous=True))
for pp in rec['constraints']:
 assert reduce2(s.sympify(pp,locals=loc).subs(su,simultaneous=True))==0
print('CANDIDATE',[(str(var),str(su[var]))for var in v],flush=True);C=D['matrix'].subs(su).applyfunc(s.expand);R=(D['frame']*C[:,:6]).applyfunc(s.expand);K=s.QQ_I;trans=s.zeros(16,6)
for j in range(6):
 for a,b in product(range(4),repeat=2):
  p=s.expand(R[4*a+b,j]);wordd=int(a==3)+int(b==3);colpar=int(j>=3);power=(wordd+colpar)%2;co=p.coeff(h,power);assert s.expand(p-co*h**power)==0;exponent=power-wordd-colpar;assert exponent%2==0;trans[4*a+b,j]=s.expand(co*L**(exponent//2))

W0=(D['frame']*C*D['frame'].T).applyfunc(s.expand);W=s.zeros(16)
for a,b,c,d in product(range(4),repeat=4):
 nd=sum(j==3 for j in(a,b,c,d));power=nd%2;pp=s.expand(W0[4*a+b,4*c+d]);cc=pp.coeff(h,power);assert s.expand(pp-cc*h**power)==0;W[4*a+b,4*c+d]=s.expand(cc*L**((power-nd)//2))
w=s.Matrix(list(W));K=s.QQ_I
co={0:DM.from_Matrix(s.ones(1,1)).convert_to(K)};words={0:[0]};dims=[1]
def rowbasis(M):
 E,piv=M.rref();return E.extract(list(range(len(piv))),list(range(M.shape[1])))
for n in range(1,5):
 F=DM.from_Matrix(s.Matrix(4**n,4**(4-n),list(w))).convert_to(K);_,rows=F.transpose().rref();B=F.extract(list(rows),list(range(F.shape[1])));_,cols=B.rref();Q=F.extract(list(range(F.shape[0])),list(cols))*B.extract(list(range(len(rows))),list(cols)).inv();assert(Q*B-F).is_zero_matrix;co[n]=Q;words[n]=list(rows);dims.append(len(rows))
assert dims==[1,4,6,4,1];ideals={};ann={};idealdims={}
for mask in range(16):
 ideals[mask]={0:DM.zeros((0,1),K)}
 for n in range(1,5):
  products=[4*word+k for word in words[n-1]for k in range(4)if mask>>k&1];M=co[n].extract(products,list(range(dims[n])))if products else DM.zeros((0,dims[n]),K);ideals[mask][n]=rowbasis(M)
 idealdims[mask]=[ideals[mask][n].shape[0]for n in range(5)]
 for n in range(1,5):
  N=ideals[mask][n].nullspace().transpose();assert(ideals[mask][n]*N).is_zero_matrix;ann[mask,n]=N
edges={mask:[]for mask in range(1,16)}
for mask in range(1,16):
 for letter in range(4):
  if not mask>>letter&1:continue
  smaller=mask^(1<<letter);equations=[];coldims=[]
  for n in range(4):
   mult=co[n+1].extract([4*word+letter for word in words[n]],list(range(dims[n+1])));E=mult*ann[smaller,n+1];equations.append(E);coldims.append(dims[n]-E.rank())
  coldims.append(1)
  for target in range(1,16):
   if idealdims[target]!=coldims:continue
   if all((ideals[target][n]*equations[n]).is_zero_matrix for n in range(4)):edges[mask].append((smaller,letter,target))
allowed=set(range(16))
while True:
 bad={mask for mask in allowed if mask and not any(smaller in allowed and target in allowed for smaller,letter,target in edges[mask])}
 if not bad:break
 allowed-=bad
print('ALLOWED',sorted(allowed),'EDGES',edges,flush=True);report={'dimensions':dims,'allowed_masks':sorted(allowed),'edges':edges,'ideal_dimensions':idealdims}
if 15 in allowed:
 table={};queue=[15]
 while queue:
  mask=queue.pop()
  if mask==0 or mask in table:continue
  choices=[edge for edge in edges[mask]if edge[0]in allowed and edge[2]in allowed];edge=min(choices,key=lambda e:(e[0].bit_count()+e[2].bit_count(),e));table[mask]=edge;queue +=[edge[0],edge[2]]
 print('FOUND_FILTRATION',table,flush=True);report['filtration']=table
 from apolar_filtration import certify_apolar_filtration
 a=s.Symbol('a');certificate=certify_apolar_filtration(w.xreplace({s.I:a*a}),a,table);report['independent_primitive_eighth_root_replay']=certificate;print('INDEPENDENT_EIGHTHROOT_FILTRATION_PASS',flush=True)
else:print('NO_COORDINATE_FILTRATION_FOUND',flush=True)
Path('work/1242_lambda3_special_coordinate_filtration_report.json').write_text(json.dumps(report,indent=2,default=str)+'\n')
