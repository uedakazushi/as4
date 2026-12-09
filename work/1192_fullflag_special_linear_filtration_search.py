import sys,json,time;sys.path.insert(0,'code')
import sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_finite_three_model import build_model
K=s.QQ_I;D=build_model(False,'simple3_flag_full');z=s.Symbol('z');z0=-1+s.I;values=json.loads(Path('work/1166_fullflag_branch1_growth_report.json').read_text())['coords'];C=D['matrix'].subs({D['symbols'][int(j)]:s.cancel(s.sympify(co,locals={'z':z}).subs(z,z0))for j,co in values.items()}).applyfunc(s.expand)
W=(D['frame']*C*D['frame'].T).applyfunc(s.expand);w=list(W);dims=[1,4,6,4,1];coord={0:DM.from_Matrix(s.ones(1,1)).convert_to(K)};words={0:[0]}
def rb(M):
 E,p=M.rref();return E.extract(list(range(len(p))),list(range(M.shape[1])))
for n in range(1,5):
 F=DM.from_Matrix(s.Matrix(4**n,4**(4-n),w)).convert_to(K);_,rows=F.transpose().rref();B=F.extract(list(rows),list(range(F.shape[1])));_,cols=B.rref();coord[n]=F.extract(list(range(F.shape[0])),list(cols))*B.extract(list(range(len(rows))),list(cols)).inv();words[n]=list(rows);assert len(rows)==dims[n]
points=[s.eye(4)[:,j]for j in range(3)];t=s.Symbol('t');L=(z+1)*(z+2)*(z*z-2);t0=s.Integer(2);g=z*(z+2)/(z*z-2)
for eps,sign in((1,1),(-1,-1),(1,-1),(-1,1)):
 aa=z+1-eps*s.I;N=-((1+eps*s.I)*z*z+(1+2*eps*s.I)*z-1+eps*s.I)+sign*(1+eps*s.I)*t;a0=s.simplify(aa.subs(z,z0));n0=s.simplify(N.subs({z:z0,t:t0}))
 if a0!=0:y=s.simplify(n0/a0)
 elif n0!=0:points.append(s.Matrix([0,s.simplify(-(1-eps*s.I)/z0),1,0]));continue
 else:y=s.simplify((s.diff(N,z)+s.diff(N,t)*s.diff(L,z)/(2*t)).subs({z:z0,t:t0}))
 points.append(s.Matrix([1,s.simplify((-(z+1-eps*s.I)/z-(1-eps*s.I)*y/z).subs(z,z0)),y,s.simplify((eps*s.I*g).subs(z,z0))]))
print('SPECIAL_POINTS',[list(map(str,pp))for pp in points],flush=True)
pointrows=[DM.from_Matrix(pp.T.applyfunc(s.expand)).convert_to(K)for pp in points]
def key(M):return tuple(tuple(row)for row in M.to_list())
subspaces=[DM.zeros((0,4),K)];lookup={key(subspaces[0]):0};queue=[0]
while queue:
 j=queue.pop(0)
 for pp in pointrows:
  S=rb(subspaces[j].vstack(pp));kk=key(S)
  if kk not in lookup:lookup[kk]=len(subspaces);subspaces.append(S);queue.append(len(subspaces)-1)
print('FLATS',len(subspaces),flush=True)
ideals={};ann={}
for j,S in enumerate(subspaces):
 ideal={0:DM.zeros((0,1),K)}
 for n in range(1,5):
  rr=[]
  for word in words[n-1]:
   for g in S.to_list():
    row=[K.zero]*dims[n]
    for l,co in enumerate(g):
     if co:
      raw=coord[n].extract([4*word+l],list(range(dims[n]))).to_list()[0];row=[a+co*b for a,b in zip(row,raw)]
    rr.append(row)
  ideal[n]=rb(DM(rr,(len(rr),len(rr[0])),K))if rr else DM.zeros((0,dims[n]),K)
 ideals[j]=ideal
 for n in range(1,5):ann[j,n]=ideal[n].nullspace().transpose()
edges={j:[]for j in range(1,len(subspaces))};processed=0
for smaller,T in enumerate(subspaces):
 for l,pp in enumerate(pointrows):
  S=rb(T.vstack(pp))
  if S.shape[0]!=T.shape[0]+1:continue
  j=lookup[key(S)];equations=[];colons=[]
  for n in range(4):
   vv=[]
   for word in words[n]:
    row=[K.zero]*dims[n+1]
    for k,co in enumerate(pp.to_list()[0]):
     if co:
      raw=coord[n+1].extract([4*word+k],list(range(dims[n+1]))).to_list()[0];row=[a+co*b for a,b in zip(row,raw)]
    vv.append(row)
   mul=DM(vv,(len(vv),len(vv[0])),K);eq=mul*ann[smaller,n+1];equations.append(eq);colons.append(rb(eq.transpose().nullspace()))
  target=lookup.get(key(colons[1]))
  if target is None:continue
  if all(ideals[target][n].shape[0]==colons[n].shape[0]and(ideals[target][n]*equations[n]).is_zero_matrix for n in range(4))and ideals[target][4].shape[0]==1:edges[j].append((smaller,l,target))
 processed+=1
 if processed%10==0:print('PROCESSED',processed,flush=True)
allowed=set(range(len(subspaces)))
while True:
 bad={j for j in allowed if j and not any(t in allowed and c in allowed for t,l,c in edges[j])}
 if not bad:break
 allowed-=bad
full=lookup[key(DM.eye(4,K))];print('ALLOWED',len(allowed),'FULL',full in allowed,flush=True);report={'points':[[str(x)for x in pp]for pp in points],'subspaces':[[[str(K.to_sympy(x))for x in row]for row in S.to_list()]for S in subspaces],'allowed':sorted(allowed),'edges':edges,'full':full}
if full in allowed:
 table={};queue=[full]
 while queue:
  j=queue.pop()
  if j==0 or j in table:continue
  choices=[e for e in edges[j]if e[0]in allowed and e[2]in allowed];edge=min(choices,key=lambda e:(subspaces[e[0]].shape[0]+subspaces[e[2]].shape[0],e));table[j]=edge;queue.extend((edge[0],edge[2]))
 report['filtration']=table;print('FOUND_GENERAL_LINEAR_FILTRATION',table,flush=True)
Path('work/1192_fullflag_special_linear_filtration_report.json').write_text(json.dumps(report,indent=2)+'\n')
