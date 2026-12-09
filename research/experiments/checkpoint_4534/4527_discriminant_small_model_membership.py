from pathlib import Path
import json,sympy as S,itertools,struct,math,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();qq,ll,ss,ff,zz=S.symbols('qq ll ss ff zz');mod=ll*ll-qq;domain=S.QQ.frac_field(qq);den=4*ll**7+3*ll**6-2*ll**5-7*ll**4+4*ll**3+3*ll**2-2*ll+1;inv=S.invert(den,mod,ll,domain=domain);sr=S.rem(-ll**4*(ll*ll-2*ll-1)*inv,mod,ll,domain=domain);fr=S.rem(ll**4*(ll*ll+2*ll-1)*inv,mod,ll,domain=domain);a,b=[S.factor(S.Poly(sr,ll).nth(j))for j in [0,1]];c,d=[S.factor(S.Poly(fr,ll).nth(j))for j in [0,1]];assert b and S.cancel(S.rem(sr*den+ll**4*(ll*ll-2*ll-1),mod,ll,domain=domain))==0
Q1=S.factor(S.cancel((ss-a*zz)**2-b*b*qq*zz*zz));Q2=S.factor(S.cancel(ff*ff-2*c*d/b*ss*zz-(c*c+d*d*qq-2*c*d*a/b)*zz*zz));qs=[S.Poly(S.cancel(z).as_numer_denom()[0],ss,ff,zz).primitive()[1].as_expr()for z in [Q1,Q2]];print('MODEL_CONICS',*[str(z)for z in qs],sep='\n',flush=True)
ctx=fmpq_mpoly_ctx.get(('qq','ss','ff','zz'));q,s,f,z=ctx.gens();zero=ctx.constant(0);delta=4*q*(q+1);W=[2*delta*f,2*((7*q*q-1)*s+q*q*z),2*q*((5*q*q+6*q-5)*s-q*q*z),delta*s,delta*f,q*((q*q+4*q-3)*s-q*q*z),-(q*q+4*q-3)*s+q*q*z,q*delta*f,delta*z];sourcectx=fmpq_mpoly_ctx.get(('qq',)+tuple('w'+str(j)for j in range(9)));D=json.load(open('work/4508_discriminant_mu3_sources.json'))
def primitive(poly):
 if not poly:return poly
 groups={}
 for m,c in poly.to_dict().items():groups.setdefault(m[1:],{})[m[0]]=c
 from flint import fmpq_poly
 h=None
 for cs in groups.values():
  p=fmpq_poly([cs.get(j,fmpq(0))for j in range(max(cs)+1)]);h=p if h is None else h.gcd(p)
 lift=ctx.from_dict({(j,0,0,0):c for j,c in enumerate(h.coeffs())if c});out,rem=divmod(poly,lift);assert not rem;return out
Q=[primitive(fmpq_mpoly(a,sourcectx).compose(q,*W))for a in D['Q']];PF=[primitive(fmpq_mpoly(a,sourcectx).compose(q,*W))for a in D['Pf']];P=primitive(fmpq_mpoly(D['P'],sourcectx).compose(q,*W));conics=[primitive(fmpq_mpoly(str(S.expand(a)).replace('**','^'),ctx))for a in qs];variables=[s,f,z];mons=[]
for ts in itertools.combinations_with_replacement(range(3),3):
 p=ctx.constant(1)
 for j in ts:p=p*variables[j]
 mons.append(p)
sources=[a*m for a in Q for m in mons]+[a*v for a in PF for v in variables];targets=[P*a for a in conics];path=Path('work/4527_discriminant_small_model_M5.bin')
with path.open('wb')as out:
 out.write(struct.pack('<IIII',0x4153344C,0,len(sources),len(targets)))
 for j,p in enumerate(sources+targets):
  groups={};den=math.lcm(*(int(c.denominator)for c in p.to_dict().values())) if p else 1
  for m,c in p.to_dict().items():key=sum(int(e)<<(4*k)for k,e in enumerate(m[1:]));groups.setdefault(key,[]).append((m[0],int(c*den)))
  out.write(struct.pack('<II',j,len(groups)))
  for row,ts in sorted(groups.items()):
   out.write(struct.pack('<QI',row,len(ts)))
   for e,c in ts:cs=str(c).encode();out.write(struct.pack('<II',e,len(cs)));out.write(cs)
report={'status':'SMALL_THREE_COORDINATE_MODEL_EXPORTED','simple_model_field_coordinates':list(map(str,[a,b,c,d])),'conics':list(map(str,conics)),'P':str(P),'substitution_W':list(map(str,W)),'source_count':len(sources),'target_count':2,'seconds':time.monotonic()-st};Path('work/4527_discriminant_small_model_M5.json').write_text(json.dumps(report,indent=2)+'\n');print('EXPORTED',len(sources),time.monotonic()-st,flush=True)
