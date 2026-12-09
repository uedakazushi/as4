import runpy
from pathlib import Path
ns=runpy.run_path('work/2304_balanced_nondeg_tone_candidate.py');globals().update(ns);K=s.QQ.algebraic_field(s.I,s.sqrt(6),s.sqrt(3));WW=WW.convert_to(K);R=R.convert_to(K);wd=[co for row in WW.to_list()for co in row];dims=[1,4,6,4,1];coord={0:DM.from_list([[K.one]],K)};words={0:[0]}
def rb(M):
 E,p=M.rref();return E.extract(list(range(len(p))),list(range(M.shape[1])))
for n in range(1,5):
 width=4**(4-n);FM=DM([wd[j*width:(j+1)*width]for j in range(4**n)],(4**n,width),K);_,rows=FM.transpose().rref();BM=FM.extract(list(rows),list(range(FM.shape[1])));_,cols=BM.rref();coord[n]=FM.extract(list(range(FM.shape[0])),list(cols))*BM.extract(list(range(len(rows))),list(cols)).inv();words[n]=list(rows);assert len(rows)==dims[n];print('TYPED_QZERO_COORD',n,flush=True)
def key(M):return tuple(tuple(row)for row in M.to_list())
def idealspace(S):
 I={0:DM.zeros((0,1),K)}
 for n in range(1,5):
  rr=[]
  for word in words[n-1]:
   for g in S.to_list():
    row=[K.zero]*dims[n]
    for l,co in enumerate(g):
     if co:
      raw=coord[n].extract([4*word+l],list(range(dims[n]))).to_list()[0];row=[a+co*b for a,b in zip(row,raw)]
    rr.append(row)
  I[n]=rb(DM(rr,(len(rr),dims[n]),K)) if rr else DM.zeros((0,dims[n]),K)
 return I

def mult(n,p):
 vv=[]
 for word in words[n]:
  row=[K.zero]*dims[n+1]
  for j,co in enumerate(p):
   if co:
    rr=coord[n+1].extract([4*word+j],list(range(dims[n+1]))).to_list()[0];row=[a+co*b for a,b in zip(row,rr)]
  vv.append(row)
 return DM(vv,(len(vv),dims[n+1]),K)
def colon(J,p):
 JJ=idealspace(J);eqs=[];CC=[]
 for n in range(4):
  eq=mult(n,p)*JJ[n+1].nullspace().transpose();eqs.append(eq);CC.append(rb(eq.transpose().nullspace()))
 candidate=CC[1];II=idealspace(candidate);valid=all(II[n].shape[0]==CC[n].shape[0] and(II[n]*eqs[n]).is_zero_matrix for n in range(4)) and II[4].shape[0]==1
 return candidate,valid
def fmt(S):return [[str(K.to_sympy(co))for co in row]for row in S.to_list()]
def point(S,J):
 for row in S.to_list():
  if rb(J.vstack(DM([row],(1,4),K))).shape[0]>J.shape[0]:return row
 raise AssertionError('Noquotientpoint')

import time
start_time=time.monotonic();zero=DM.zeros((0,4),K);full=DM.eye(4,K);spaces=[zero];lookup={key(zero):0};ideals={0:{n:DM.zeros((0,dims[n]),K)for n in range(5)}};ann={0:{n:DM.eye(dims[n],K)for n in range(5)}};edges={};points=[]

def add(S):
 S=rb(S);kk=key(S)
 if kk in lookup:return lookup[kk]
 j=len(spaces);spaces.append(S);lookup[kk]=j;ideals[j]=idealspace(S);ann[j]={n:ideals[j][n].nullspace().transpose()for n in range(5)};edges[j]=[];return j
basic=[DM.from_Matrix(s.eye(4)[j,:]).convert_to(K)for j in range(4)]+[DM.from_Matrix(s.Matrix([[0,1,(-1+s.I*s.sqrt(3))/2,0]])).convert_to(K),DM.from_Matrix(s.Matrix([[0,1,(-1-s.I*s.sqrt(3))/2,0]])).convert_to(K)]
queue=[0]
while queue:
 j=queue.pop(0)
 for pointM in basic:
  before=len(spaces);target=add(spaces[j].vstack(pointM))
  if len(spaces)>before:queue.append(target)
fullid=lookup[key(full)];print('INITIAL_CLOSURE_IDEALS',len(spaces),flush=True);processed=set();roundn=0;found=False
while len(spaces)<=160 and time.monotonic()-start_time<100:
 newcount=0;roundn+=1;limit=len(spaces)
 for I in range(1,limit):
  for J in range(limit):
   if (I,J)in processed:continue
   processed.add((I,J));SI,SJ=spaces[I],spaces[J]
   if SI.shape[0]!=SJ.shape[0]+1 or not(SJ*SI.nullspace().transpose()).is_zero_matrix:continue
   pp=point(SI,SJ);equations=[];colons=[]
   for n in range(4):
    eq=mult(n,pp)*ann[J][n+1];equations.append(eq);colons.append(rb(eq.transpose().nullspace()))
   C1=colons[1]
   if not C1.shape[0]:continue
   target=lookup.get(key(C1));CI=ideals[target]if target is not None else idealspace(C1)
   valid=all(CI[n].shape[0]==colons[n].shape[0]and(CI[n]*equations[n]).is_zero_matrix for n in range(4))and CI[4].shape[0]==1
   if not valid:continue
   if target is None:target=add(C1);newcount+=1
   points.append(pp);edges[I].append((J,len(points)-1,target))
 allowed=set(range(len(spaces)))
 while True:
  bad={j for j in allowed if j and not any(a in allowed and c in allowed for a,b,c in edges.get(j,[]))}
  if not bad:break
  allowed-=bad
 print('COLON_CLOSURE_ROUND',roundn,'IDEALS',len(spaces),'NEW',newcount,'EDGES',sum(map(len,edges.values())),'ALLOWED',len(allowed),'FULL',fullid in allowed,flush=True)
 if fullid in allowed:found=True;break
 if not newcount:break
witness={'scope':'Exacttypedalgebraic-fieldcolonclosure;originalEfinite14641alreadychecked','found':found,'space_count':len(spaces),'edge_count':sum(map(len,edges.values()))}
if found:
 table={};todo=[fullid]
 while todo:
  j=todo.pop()
  if j==0 or j in table:continue
  choices=[edge for edge in edges[j]if edge[0]in allowed and edge[2]in allowed];edge=min(choices,key=lambda ee:(spaces[ee[0]].shape[0]+spaces[ee[2]].shape[0],ee));table[j]=edge;todo.extend((edge[0],edge[2]))
 used={0}|set(table)|{ee[0]for ee in table.values()}|{ee[2]for ee in table.values()};witness.update(filtration=table,full=fullid,points=[[str(K.to_sympy(co))for co in row]for row in points],subspaces={j:[[str(K.to_sympy(co))for co in row]for row in spaces[j].to_list()]for j in used});print('COLON_CLOSURE_KOSZUL_FILTRATION_FOUND',len(table),flush=True)
Path('work/2311_balanced_nondeg_tone_colon_closure.json').write_text(json.dumps(witness,indent=2)+'\n')
