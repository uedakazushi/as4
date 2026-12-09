from pathlib import Path
import json,struct,math,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();old=json.load(open('work/5889_double_surface_conditional_model.json'));meta=json.load(open('work/5900_conditional_parameter_module.json'));oc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));pc=fmpq_mpoly_ctx.get(('k','tau'));uc=fmpq_mpoly_ctx.get(tuple('u'+str(i)for i in range(8))+('k','tau'));U=list(uc.gens()[:8]);k,tau=uc.gens()[8:];z=uc.constant(0);one=uc.constant(1);A=[fmpq_mpoly(p,pc)for p in meta['targets'][0]['linear_coefficients']];D=A[7];free=[j for j in range(9)if j!=7]
def emb(p):return uc.from_dict({(0,)*8+e:c for e,c in p.to_dict().items()})
images=[None]*9
for i,j in enumerate(free):images[j]=emb(D)*U[i]
images[7]=one-sum((emb(A[j])*U[free.index(j)]for j in free),z);assert sum((emb(c)*im for c,im in zip(A,images)),z)==emb(D)
def primitive(p):
 if not p:return p,'0'
 dd={}
 for e,c in p.to_dict().items():dd.setdefault(e[:8],{})[e[8:]]=c
 g=pc.constant(0)
 for terms in dd.values():g=g.gcd(pc.from_dict(terms))
 p//=emb(g);den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;num=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/num,str(g)
Q=[primitive(fmpq_mpoly(p,oc).compose(*(images+[k,tau])))for p in old['quadrics']];P,pcnt=primitive(fmpq_mpoly(old['P'],oc).compose(*(images+[k,tau])));data=Path('work/5894_double_surface_conditional_708_plus9.bin').read_bytes();pos=16;Phi=[]
def ui():
 global pos
 v=struct.unpack_from('<I',data,pos)[0];pos+=4;return v
def uq():
 global pos
 v=struct.unpack_from('<Q',data,pos)[0];pos+=8;return v
for j in range(717):
 ui();terms={}
 for _ in range(ui()):
  r=uq()
  for _ in range(ui()):
   e,ln=ui(),ui();c=int(data[pos:pos+ln]);pos+=ln
   if 675<=j<708:terms[tuple((r>>(4*h))&15 for h in range(9))+(e&255,(e>>8)&255)]=c
 if 675<=j<708:Phi.append(primitive(oc.from_dict(terms).compose(*(images+[k,tau]))))
assert pos==len(data)and len(Phi)==33
polys=[p for p,g in Q+Phi];text='ring R=(0,k,tau),(zz,'+','.join('u'+str(i)for i in range(8))+'),dp;\nideal J='+',\n'.join(str(p)for p in polys)+',\n1-zz*('+str(P)+');\nprint("AFFINE_A0_NONZERO_ALL48_SOURCES_LOADED");\nmatrix T;\nideal G=liftstd(J,T);\nprint("AFFINE_A0_NONZERO_LIFTSTD_COMPLETED");size(G);\nfor(int j=1;j<=size(G);j++){if(G[j]==1){print("UNIT_CERTIFICATE_COLUMN="+string(j));for(int i=1;i<=nrows(T);i++){if(T[i,j]!=0){print("T_"+string(i)+"="+string(T[i,j]));}}}}\nquit;\n';Path('work/6013_affine_A0_nonzero_refutation_QQ.sing').write_text(text)
report={'status':'AFFINE_A0_EQUALS_D_PATCH_REFUTATION_INPUT_NOT_PROOF','D':str(D),'images':list(map(str,images)),'A0_image':str(D),'free':free,'quadrics':list(map(str,[p for p,g in Q])),'Phi33':list(map(str,[p for p,g in Phi])),'P':str(P),'source_parameter_contents':[g for p,g in Q+Phi],'P_parameter_content':pcnt,'source_degrees':[int(p.total_degree())for p in polys],'seconds':time.monotonic()-st};Path('work/6013_affine_A0_nonzero_source_model.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'Qterms',sum(len(p)for p,g in Q),'Phi33terms',sum(len(p)for p,g in Phi),'seconds',report['seconds'],flush=True)
