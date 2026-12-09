from sympy.polys.matrices import DomainMatrix as DM
import sys,json;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from itertools import product
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
D=build_model(False,'simple3_flag_full');v=D['symbols'];loc={str(q):q for q in v};data=json.loads(Path('work/1152_simple_full_filtered_Schur_elimination_report.json').read_text());base={v[0]:1,v[1]:-1,v[2]:1,v[3]:-s.Rational(4,3),v[5]:-s.Rational(2,3),v[6]:-2,v[7]:1,v[8]:-s.Rational(4,3),v[10]:s.Rational(1,2)};su=dict(base)
for kind in('middle_solutions','high_solutions'):
 for name,co in data[kind].items():su[loc[name]]=s.cancel(s.sympify(co,locals=loc).subs(base))
C=D['matrix'].subs(su).applyfunc(s.expand)
K=s.QQ_I
W=(D['frame']*C*D['frame'].T).applyfunc(s.expand);P=s.eye(4);TT=s.kronecker_product(P,P);W=(TT*W*TT.T).applyfunc(s.expand);w=s.Matrix(list(W));co={0:DM.from_Matrix(s.ones(1,1)).convert_to(K)};words={0:[0]};dims=[1]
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
Path('work/1173_fullflag_branch1_coordinate_filtration_report.json').write_text(json.dumps(report,indent=2,default=str)+'\n')
