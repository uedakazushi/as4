import runpy
from pathlib import Path
ns=runpy.run_path('work/2243_balanced_nondeg_qzero_candidate.py');globals().update(ns);wd=[co for row in WW.to_list()for co in row];dims=[1,4,6,4,1];coord={0:DM.from_list([[K.one]],K)};words={0:[0]}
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
uplus=DM.from_Matrix(s.Matrix([[0,1,s.I,0]])).convert_to(K);uminus=DM.from_Matrix(s.Matrix([[0,1,-s.I,0]])).convert_to(K);base=rb(uplus.vstack(uminus));planes=[base];gens=[];records=[];current=base
for n in range(24):
 choices=[J for J in [uplus,uminus] if rb(current.vstack(J)).shape[0]==current.shape[0]]
 assert choices,fmt(current)
 J=choices[0]
 assert rb(current.vstack(J)).shape[0]==current.shape[0]
 pp=point(current,J);target,valid=colon(J,pp);print('CYCLE',n,'I',fmt(current),'p',[str(K.to_sympy(co))for co in pp],'TARGET',fmt(target),'VALID',valid,flush=True);records.append({'I':fmt(current),'J':fmt(J),'p':[str(K.to_sympy(co))for co in pp],'target':fmt(target),'valid':valid});gens.append(pp)
 if key(target)==key(base):print('CYCLE_CLOSED',n+1,flush=True);break
 planes.append(target);current=target
if len(planes)>=3:
 H1=rb(base.vstack(DM([gens[1]],(1,4),K)));H0,valid=colon(base,gens[1]);print('H_PAIR',fmt(H1),fmt(H0),'VALID',valid,flush=True)
 for J in planes:
  if J.shape[0]+1!=H0.shape[0]or rb(H0.vstack(J)).shape[0]!=H0.shape[0]:continue
  pp=point(H0,J);target,valid=colon(J,pp);print('H0_STEP',fmt(J),'TARGET',fmt(target),'VALID',valid,'MATCH',key(target)==key(H1),flush=True)

full=DM.eye(4,K)
pp=point(full,H0);cc,vv=colon(H0,pp);print('M_STEP',fmt(cc),vv,flush=True)
