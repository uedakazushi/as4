from pathlib import Path
import json,itertools,math,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();d=json.load(open('work/5936_five_after_quadric_K_model.json'));lm=json.load(open('work/5940_five_all258_three_PL.json'));old=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(5))+('k','tau'));Q=[fmpq_mpoly(p,old)for p in d['quadrics']];L=[fmpq_mpoly(p,old)for p in lm['target_linears']];pc=fmpq_mpoly_ctx.get(('k','tau'));zero=pc.constant(0);one=pc.constant(1);rows=[]
for ll in L:
 row=[zero for j in range(5)]
 for ex,c in ll.to_dict().items():assert sum(ex[:5])==1;j=next(j for j in range(5)if ex[j]);row[j]+=pc.from_dict({ex[5:]:c})
 rows.append(row)
A=rows[:2];det=A[0][0]*A[1][1]-A[0][1]*A[1][0];assert det;cx=fmpq_mpoly_ctx.get(('m0','m1','s','f','w','k','tau'));M0,M1,ss,ff,ww,kk,tt=cx.gens();z=cx.constant(0)
def embed(p):return cx.from_dict({(0,)*5+ex:c for ex,c in p.to_dict().items()})
free=[ss,ff,ww];rhs=[M0-sum((embed(A[0][j])*free[j-2]for j in range(2,5)),z),M1-sum((embed(A[1][j])*free[j-2]for j in range(2,5)),z)];images=[embed(A[1][1])*rhs[0]-embed(A[0][1])*rhs[1],-embed(A[1][0])*rhs[0]+embed(A[0][0])*rhs[1]]+[embed(det)*v for v in free]

def primitive(p):
 if not p:return p
 dd={}
 for ex,c in p.to_dict().items():dd.setdefault(ex[:5],{})[ex[5:]]=c
 g=zero
 for v in dd.values():g=g.gcd(pc.from_dict(v))
 if g:p//=embed(g)
 den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;gg=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/gg
adapted=[primitive(q.compose(*(images+[kk,tt])))for q in Q];mons=sorted({tuple(w.count(i)for i in range(5))for w in itertools.combinations_with_replacement(range(5),2)});where={e:i for i,e in enumerate(mons)};prime=1009

def value(p):return sum(int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)*pow(8,int(a),prime)*pow(9,int(b),prime)for(a,b),c in p.to_dict().items())%prime
vec=[]
for p in adapted:
 v=[0]*15
 for ex,c in p.to_dict().items():v[where[ex[:5]]]=(v[where[ex[:5]]]+int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)*pow(8,int(ex[5]),prime)*pow(9,int(ex[6]),prime))%prime
 vec.append(v)
R,rank=nmod_mat([[v[j]for v in vec]for j in range(15)],prime).rref();assert rank==5;ids=[next(j for j in range(15)if R[i,j])for i in range(rank)];base=[adapted[j]for j in ids];plane=lambda p:p.compose(z,z,ss,ff,ww,kk,tt);q0=next(i for i,p in enumerate(base)if plane(p));base[0],base[q0]=base[q0],base[0];r0=plane(base[0]);ex0=next(iter(r0.to_dict()))[:5]

def coefficient(p,exp):return pc.from_dict({ex[5:]:c for ex,c in p.to_dict().items()if ex[:5]==exp})
a0=coefficient(base[0],ex0);qzero=[]
for p in base[1:]:
 a=coefficient(p,ex0);q=primitive(embed(a0)*p-embed(a)*base[0]);assert not plane(q);qzero.append(q)
u_ctx=fmpq_mpoly_ctx.get(('k','tau','u'));K,T,U=u_ctx.gens();uz=u_ctx.constant(0);uo=u_ctx.constant(1);E=[]
for q in qzero:
 row=[uz for j in range(5)]
 for ex,c in q.to_dict().items():
  exp=list(ex[:5]);j=0 if exp[0]else 1;assert exp[j];exp[j]-=1;col=next(j for j in range(5)if exp[j]);co=u_ctx.from_dict({(ex[5],ex[6],1 if j==0 else 0):c});row[col]+=co
 E.append(row)
E.append([uo,-U,uz,uz,uz]);cache={}
def minor(ri,ci):
 key=(tuple(ri),tuple(ci))
 if key in cache:return cache[key]
 if not ri:return uo
 p=sum(((-1 if j%2 else 1)*E[ri[0]][col]*minor(ri[1:],ci[:j]+ci[j+1:])for j,col in enumerate(ci)),uz);cache[key]=p;return p
X=[(-1 if j%2 else 1)*minor([0,1,2,3],[i for i in range(5)if i!=j])for j in range(5)];assert all(not sum((E[i][j]*X[j]for j in range(5)),uz)for i in range(5));g=uz
for p in X:g=g.gcd(p)
assert g;X=[p//g for p in X];print('PRIMITIVE_GENERIC_KERNEL_U_DEGREES',[max((int(e[2])for e in p.monoms()),default=-1)for p in X],'SEC',time.monotonic()-st,flush=True)
D=uz
for i in range(5):
 for j in range(5):D=D.gcd(minor([h for h in range(5)if h!=i],[h for h in range(5)if h!=j]))
print('RANK_DROP_D_TERMS',len(D),'SEC',time.monotonic()-st,flush=True)
transP=primitive(fmpq_mpoly(d['P'],old).compose(*(images+[kk,tt])));sub=X+[K,T];Pval=transP.compose(*sub);print('MIDDLE_KERNEL_PZERO',not Pval,'SEC',time.monotonic()-st,flush=True)
report={'status':'EXACT_PENCIL_GEOMETRY_AUDIT_NOT_YET_FULL_MARKER_EXCLUSION','coordinate_determinant':str(det),'adapted_images':list(map(str,images)),'selected_Q_indices':ids,'quadric_conic':str(base[0]),'four_quadrics_vanishing_marker_plane':list(map(str,qzero)),'matrix_E':[[str(p)for p in row]for row in E],'primitive_kernel':list(map(str,X)),'rank_drop_D':str(D),'kernel_P_zero':not Pval,'adapted_P':str(transP),'seconds':time.monotonic()-st};Path('work/5943_five_marker_pencil_geometry.json').write_text(json.dumps(report,indent=2)+'\n');print('PENCIL_GEOMETRY_COMPLETE',time.monotonic()-st,flush=True)
