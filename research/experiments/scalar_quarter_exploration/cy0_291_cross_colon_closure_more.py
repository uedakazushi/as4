import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
src=json.load(open('work/291_cross_filtration.json'));coord={int(n):s.Matrix(C)for n,C in src['coordinates'].items()};words={int(n):v for n,v in src['basis_words'].items()};dims=src['dimensions'];field=s.QQ_I

def rb(M):
 if M.rows==0:return M
 dm=DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(field);R,p=dm.rref();return R.to_Matrix()[:len(p),:]
def ker(M):return DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(field).nullspace().to_Matrix().T
def key(M):return tuple(map(str,M))
spaces=[];lookup={};forms=[];formlookup={};ideals={};ann={};mult={};steps={};seen=set()
def form(v):
 vv=rb(s.Matrix(1,4,list(v)));kk=key(vv)
 if kk not in formlookup:formlookup[kk]=len(forms);forms.append(vv)
 return formlookup[kk]
def space(M):
 V=rb(M);kk=(V.rows,key(V))
 if kk in lookup:return lookup[kk]
 i=len(spaces);lookup[kk]=i;spaces.append(V);steps[i]=[];II={0:s.zeros(0,1)}
 for n in range(1,5):
  prod=s.Matrix([[sum(V[j,k]*coord[n][4*word+k,c]for k in range(4))for c in range(dims[n])]for j in range(V.rows)for word in words[n-1]])if V.rows else s.zeros(0,dims[n]);II[n]=rb(prod)
 ideals[i]=II;ann[i]={n:ker(II[n])for n in range(1,5)}
 for row in V.tolist():form(row)
 return i
for mask in range(16):space(s.eye(4)[[j for j in range(4)if mask>>j&1],:])
for i in range(4):
 for j in range(i+1,4):
  for k in [1,-1,s.I,-s.I]:
   vv=[0]*4;vv[i]=1;vv[j]=k;form(vv)
for round0 in range(8):
 ns,nf=len(spaces),len(forms);added=0
 for J in range(ns):
  if spaces[J].rows==4:continue
  for x in range(nf):
   if(J,x)in seen:continue
   seen.add((J,x));V=rb(spaces[J].col_join(forms[x]));
   if V.rows!=spaces[J].rows+1:continue
   if x not in mult:mult[x]={n:s.Matrix([[sum(forms[x][k]*coord[n+1][4*word+k,c]for k in range(4))for c in range(dims[n+1])]for word in words[n]])for n in range(4)}
   eq={n:(mult[x][n]*ann[J][n+1]).applyfunc(s.expand)for n in range(4)};KK=rb(ker(eq[1].T).T)
   if KK.rows==0:continue
   K=space(KK);valid=True
   for n in range(4):
    En=eq[n];T=ideals[K][n];rank=len(DomainMatrix.from_Matrix(En).convert_to(field).rref()[1])
    if T.rows!=dims[n]-rank or (T*En).applyfunc(s.expand)!=s.zeros(T.rows,En.cols):valid=False;break
   if valid and ideals[K][4].rows==1:
    I=space(V);steps[I].append([J,x,K]);added+=1
 allowed=set(range(len(spaces)))
 while True:
  small={0}|{i for i in allowed if i and any(j in allowed and k in allowed for j,x,k in steps[i])}
  if small==allowed:break
  allowed=small
 full=[i for i in allowed if spaces[i].rows==4];print('round',round0,'spaces',len(spaces),'forms',len(forms),'validsteps',added,'allowed',len(allowed),'full',full,flush=True)
 if full or (len(spaces)==ns and len(forms)==nf)or len(spaces)>400:break
out={'spaces':[M.tolist()for M in spaces],'forms':[M.tolist()for M in forms],'steps':steps,'allowed':sorted(allowed),'full':full};Path('work/291_cross_colon_closure_more.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
