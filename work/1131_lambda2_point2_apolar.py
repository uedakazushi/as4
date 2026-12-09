import sys,json
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_finite_three_model import build_model
K=s.QQ_I;D=build_model(True,'simple3_lambda2');v=D['symbols'];values={int(j):s.sympify(co,locals={'n':s.Integer(0)})for j,co in {0:'1',1:'n - 3/4',2:'1',4:'-3/2',5:'2*n - 5/4',6:'n - 1/4',7:'1',8:'1 - 2*n',9:'-2*n**2 + 3*n - 9/8',10:'n/2 - 1/8',11:'2*n + 1/2',12:'-3/2',13:'n',14:'4*n**2 - 5*n + 5/2'}.items()};C=D['matrix'].subs({var:values.get(j,0)for j,var in enumerate(v)});W=(D['frame']*C*D['frame'].T).applyfunc(s.expand);P=s.eye(4);P[:,3]=s.Matrix([s.sympify(q)for q in ['1', '-10/17 + 6*I/17', '-6/17 - 10*I/17', '8/17 + 2*I/17']]);TT=s.kronecker_product(P.T,P.T);W=(TT*W*TT.T).applyfunc(s.expand);w=s.Matrix(list(W));co={0:DM.from_Matrix(s.ones(1,1)).convert_to(K)};words={0:[0]};dims=[1]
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
Path('work/1131_lambda2_point2_apolar_report.json').write_text(json.dumps(report,indent=2,default=str)+'\n')
