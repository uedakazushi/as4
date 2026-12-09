"""Select a QQ-independent constant-weight basis modulo p, then solve over QQ.
The modular calculation selects columns only; no modular result proves membership.
"""
from pathlib import Path
import importlib,json,time,resource
from flint import fmpq_poly,fmpq,fmpq_mat,nmod_poly,nmod_mat
resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2));start=time.monotonic();m=importlib.import_module('8218_univariate_quotient_lift');data=json.load(open('work/8285_primitive_linear_rows_large_numerators.json'));mass={r['source']:r['NN']for r in data['source_mass']};word=16846849;by={r['source']:r for r in data['records']if r['word']==word};Nc=m.poly(by[178]['N']);d=Nc.to_dict();A=fmpq_poly([d.get((i,1),0)for i in range(3)]);B=fmpq_poly([d.get((i,0),0)for i in range(3)])
def qnumerator(p):
 degree=max((b for a,b in p.to_dict()),default=0);F=fmpq_poly([])
 for(a,b),c in p.to_dict().items():F+=fmpq_poly([0]*a+[c])*(-B)**b*A**(degree-b)
 return F,degree
def powmod(base,e,mod):
 out=fmpq_poly([1])
 while e:
  if e&1:out=(out*base)%mod
  base=(base*base)%mod;e>>=1
 return out
prime=1009
def modular(F):
 coeff=[]
 for c in F:coeff.append(int(c.numerator)*pow(int(c.denominator),-1,prime)%prime)
 return nmod_poly(coeff,prime)
F1,d1=qnumerator(m.poly(by[1419]['N']));dim=int(F1.degree());Fp=modular(F1);Ap=modular(A);g,ip,z=Ap.xgcd(Fp);assert g==nmod_poly([1],prime)
keys=[];inputs={};images=[]
for key in sorted(by,key=lambda key:(mass[key],key)):
 if key in [178,1419]:continue
 F,degree=qnumerator(m.poly(by[key]['N']))
 if not F:continue
 inputs[key]=(F,degree);image=(modular(F)*ip.pow_mod(degree,Fp))%Fp;keys.append(key);images.append(image)
 if len(keys)>=36:break
matrix=nmod_mat(dim,len(keys),[images[j][i]for i in range(dim)for j in range(len(keys))],prime);R,rank=matrix.rref();pivots=[next(j for j in range(len(keys))if R[i,j])for i in range(rank)];print('MODULAR_QUOTIENT_COLUMN_BASIS',rank,len(keys),flush=True);assert rank==dim,'selected columns not full rank modulo p; no QQ negative conclusion'
selected=[keys[j]for j in pivots];gg,iv,z=A.xgcd(F1);assert gg==fmpq_poly([1]);qq=[]
for key in selected:
 F,degree=inputs[key];image=(F*powmod(iv,degree,F1))%F1;qq.append(image)
 print('QQ_IMAGE',key,flush=True)
mat=fmpq_mat(dim,dim,[qq[j][i]for i in range(dim)for j in range(dim)]);target=fmpq_mat(dim,1,[1]+[0]*(dim-1));solution=mat.solve(target);assert mat*solution==target
answer={key:solution[j,0]for j,key in enumerate(selected)if solution[j,0]};digits=max(len(str(c))for c in answer.values());print('EXACT_QQ_CONSTANT_WEIGHTS',len(answer),digits,flush=True)
result=dict(status='EXACT_QQ_FINITE_QUOTIENT_CONSTANT_RELATION_FULL_R_LIFT_PENDING',input_raw_sha256=data['input_raw_sha256'],word=word,carrier=178,second_carrier=1419,modular_prime=prime,selected_keys=selected,constant_weights={str(key):str(c)for key,c in answer.items()},max_constant_characters=digits,seconds=time.monotonic()-start,modular_selection_not_used_as_membership_proof=True)
Path('work/8301_exact_constant_quotient_relation.json').write_text(json.dumps(result,indent=2)+'\n')
