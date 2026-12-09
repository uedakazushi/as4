from pathlib import Path
import json,struct,time,sys
from flint import nmod_mat,ctx as flintctx
s=Path('work/3834_verify_original_axis_weights.py').read_text();s=s[:s.index('for rec,power')];exec(compile(s,'fresh_original_axis_Pf_targets','exec'));st=time.monotonic();p=1009;flintctx.threads=3;even=[1,3,4,6,8,11];targets=[P*L*v[j]for L in Ls for j in even];td=[]
for q in targets:
 d={}
 for m,c in q.to_dict().items():
  key=sum(int(m[j])<<(4*j)for j in range(12));val=int(c.numerator)*pow(int(c.denominator),-1,p)*pow(2,int(m[12]),p)%p;d[key]=(d.get(key,0)+val)%p
 td.append({k:v for k,v in d.items()if v})
raw=memoryview(Path('work/3818_axis_M5_GF.bin').read_bytes());pos=0

def get(fmt):
 global pos
 v=struct.unpack_from(fmt,raw,pos);pos+=struct.calcsize(fmt);return v
magic,pp,ns,nt=get('<IIII');assert magic==0x4153344D and pp==p;sr=[];keys=set(k for d in td for k in d)
for col in range(ns+nt):
 key,count=get('<II');d={}
 for _ in range(count):
  r,n=get('<QI');value=0
  for _ in range(n):e,c=get('<II');assert e<256;value=(value+c*pow(2,e,p))%p
  if col<ns and value:d[r]=value;keys.add(r)
 if col<ns:sr.append(d)
assert pos==len(raw);del raw;mons=sorted(keys);mi={k:j for j,k in enumerate(mons)};M=nmod_mat(ns,len(mons),p)
for i,d in enumerate(sr):
 for k,c in d.items():M[i,mi[k]]=c
E,rank=M.rref();del M;EB=nmod_mat([[int(E[i,j])for j in range(len(mons))]for i in range(rank)],p);piv=[next(j for j in range(len(mons))if E[i,j])for i in range(rank)];del E
TT=nmod_mat([[d.get(k,0)for k in mons]for d in td],p);coeff=nmod_mat([[int(TT[i,j])for j in piv]for i in range(18)],p);rem=TT-coeff*EB;members=[i for i in range(18)if all(not rem[i,j]for j in range(len(mons)))];print('ALL_EVEN_ANNIHILATOR_GF_MEMBERS',members,'rank',rank,'seconds',time.monotonic()-st,flush=True)
records=[]
for a in range(3):
 R=nmod_mat([[int(rem[6*a+i,j])for j in range(len(mons))]for i in range(6)],p);N,nul=R.transpose().nullspace();basis=[[int(N[i,j])for i in range(6)]for j in range(nul)];rec={'L_index':a,'coordinate_even_members':[even[j]for j in range(6)if 6*a+j in members],'annihilator_linear_space_dimension':nul,'coefficient_basis':basis};records.append(rec);print(rec,flush=True)
assert all(any(m[j]for j in even)for m in P.to_dict())
Path('work/3838_even_annihilator_GF_profile.json').write_text(json.dumps({'status':'GF_FIXED_X2_ONLY_NOT_NECESSITY_PROOF','prime':p,'x':2,'source_rank':rank,'members':members,'records':records,'P_in_even_coordinate_ideal_symbolically':True,'seconds':time.monotonic()-st},indent=2)+'\n')
