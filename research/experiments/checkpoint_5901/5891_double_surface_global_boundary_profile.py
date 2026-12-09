from pathlib import Path
import runpy,json,itertools,time,functools
from flint import fmpq,fmpq_mpoly_ctx,nmod_mat
st=time.monotonic();m=runpy.run_path('work/5889_build_double_surface_global_split_model.py');wc=m['wc'];images=m['images'];old=m['old'];a,b=m['a'],m['b'];small=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9)));W=small.gens();zero=small.constant(0);one=small.constant(1);prime=1009
for r,T in[(2,3),(3,3),(-1,3)]:
 kval=r**3;tval=T*T;Z=[p.compose(*(list(W)+[small.constant(kval),small.constant(tval)]))for p in images];dv=m['D'].to_dict();den=sum((c*kval**ex[0]*tval**ex[1]for ex,c in dv.items()),fmpq(0));assert den;V=[p/den*fmpq(r)**(-a[j])*fmpq(T)**b[j]for j,p in enumerate(Z)];x=fmpq(r)**2+2/fmpq(r);y=2*fmpq(r)+fmpq(r)**(-2);sub=V+[small.constant(x),small.constant(y),small.constant(T)];C=[[p.compose(*sub)for p in row]for row in m['C']]
 @functools.cache
 def pf(ix):
  if not ix:return one
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 Q=[p.compose(*sub)for p in m['Q']];P=pf(tuple(range(6)));allpf=[pf(ix)for ix in itertools.combinations(range(12),8)];border=[pf(tuple(range(6))+ij)for ij in itertools.combinations(range(6,12),2)];sources=[q*W[i]*W[j]for q in Q for i in range(9)for j in range(i,9)]+allpf;
 bc=fmpq_mpoly_ctx.get(tuple('b'+str(i)for i in range(8)));BW=bc.gens();bz=bc.constant(0)
 for chart,last in [('V11zero',bz),('genericlinearzero',-sum(((j+1)*w for j,w in enumerate(BW)),bz))]:
  sub8=list(BW)+[last];BQ=[q.compose(*sub8)for q in Q];BP=[p.compose(*sub8)for p in allpf[:33]];BS=[q*BW[i]*BW[j]for q in BQ for i in range(8)for j in range(i,8)]+BP;bm=sorted({tuple(w.count(i)for i in range(8))for w in itertools.combinations_with_replacement(range(8),4)});bw={e:i for i,e in enumerate(bm)}
  def bv(p):
   v=[0]*330
   for ex,c in p.to_dict().items():v[bw[ex]]=int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
   return v
  br=nmod_mat([bv(p)for p in BS],prime).rank();print('DOUBLE_BOUNDARY_GF_PROFILE',r,T,chart,br,'codim',330-br,flush=True)
 if r==2:
  text='ring R=1009,('+','.join('w'+str(i)for i in range(9))+'),dp;\noption(redSB);\nideal I='+',\n'.join(str(p)for p in Q+allpf[:33])+';\npoly P='+str(P)+';\nideal G=std(I);\nprint("RAW_GB_SIZE");size(G);print("RAW_KRULL_DIM");dim(G);print("RAW_HILB");hilb(G,1);\nideal GP=std(G,P);print("PZERO_KRULL_DIM");dim(GP);print("PZERO_HILB");hilb(GP,1);\nquit;\n';Path('work/5891_double_surface_global_point_geometry.sing').write_text(text)
 targets=[P*w for w in W];mons=sorted({tuple(w.count(i)for i in range(9))for w in itertools.combinations_with_replacement(range(9),4)});wh={e:i for i,e in enumerate(mons)}
 def vector(p):
  v=[0]*495
  for ex,c in p.to_dict().items():v[wh[ex]]=int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
  return v
 A=nmod_mat([vector(p)for p in sources],prime);R,rank=A.rref();piv=[next(j for j in range(495)if R[i,j])for i in range(rank)];B=[]
 for j,p in enumerate(targets):
  v=vector(p)
  for i,col in enumerate(piv):
   c=v[col]
   if c:v=[(aa-c*int(R[i,z]))%prime for z,aa in enumerate(v)]
  B.append(v+[1 if i==j else 0 for i in range(9)])
 RR,rr=nmod_mat(B,prime).rref();lines=[[int(RR[i,495+j])for j in range(9)]for i in range(9)if not any(RR[i,j]for j in range(495))];qrank=nmod_mat([vector(p)for p in sources[:675]],prime).rank();brank=nmod_mat([vector(p)for p in sources[:675]+border],prime).rank();print('FULL495_CONDITIONAL_DOUBLE_PL_PROFILE','r',r,'k',kval,'tau',tval,'rankQ',qrank,'rankBorder',brank,'rankFull',rank,'PLnecess',len(lines),'linears',lines,'seconds',time.monotonic()-st,flush=True)
