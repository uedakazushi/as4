import sys,json,time,sympy as s
sys.path.insert(0,'code')
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');rec=json.loads(Path('work/1231_lambda3_QQ_low23_quadratic_growth_report.json').read_text());h=s.Symbol('h');loc={str(q):q for q in D['symbols']};loc['h']=h;coords={loc[k]:s.sympify(p,locals=loc)for k,p in rec['v_coordinates'].items()};C=D['matrix'].subs(coords,simultaneous=True);WW=(D['frame']*C*D['frame'].T).applyfunc(s.expand);L=s.sympify(rec['L']);W=s.zeros(16,16)
for row in range(16):
 for col in range(16):
  n=sum(q==3 for q in(row//4,row%4,col//4,col%4));p=WW[row,col];power=n%2;co=s.expand(p).coeff(h,power);assert s.expand(p-co*h**power)==0;W[row,col]=s.expand(co*L**((power-n)//2)/s.Integer(3456)**n)
pointsrec=json.loads(Path('work/1302_lambda3_special_modular_points_report.json').read_text());prime=pointsrec['prime'];ii=pointsrec['i'];K=s.GF(prime)
def gf(c):
 a,b=s.expand(c).as_real_imag();return(int(a.p)*pow(int(a.q)%prime,-1,prime)+ii*int(b.p)*pow(int(b.q)%prime,-1,prime))%prime
W=W.applyfunc(gf);R=s.Matrix([[gf(s.sympify(c))for c in row]for row in json.loads(Path('work/1268_lambda3_special_relations.json').read_text())]);DR=DM.from_Matrix(R.T).convert_to(K);DW=DM.from_Matrix(W).convert_to(K);assert DR.rank()==6 and DW.rank()==6 and DW.vstack(DR).rank()==6
w=list(W);dims=[1,4,6,4,1];coord={0:DM.from_Matrix(s.ones(1,1)).convert_to(K)};words={0:[0]}
def rb(M):
 E,p=M.rref();return E.extract(list(range(len(p))),list(range(M.shape[1])))
for n in range(1,5):
 F=DM.from_Matrix(s.Matrix(4**n,4**(4-n),w)).convert_to(K);_,rows=F.transpose().rref();B=F.extract(list(rows),list(range(F.shape[1])));_,cols=B.rref();coord[n]=F.extract(list(range(F.shape[0])),list(cols))*B.extract(list(range(len(rows))),list(cols)).inv();words[n]=list(rows);assert len(rows)==dims[n]
points=[s.Matrix(p)for p in pointsrec['points']];pointrows=[DM.from_Matrix(pp.T).convert_to(K)for pp in points]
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
Path('work/1305_lambda3_special_modular_filtration_report.json').write_text(json.dumps(report,indent=2)+'\n')
