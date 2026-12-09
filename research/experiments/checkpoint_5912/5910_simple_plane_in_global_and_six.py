from pathlib import Path
import json,sys,time,itertools,math
import sympy as S
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code');from first_I_double_cubic_simple_marked_growth import build_simple_marked_chart
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
st=time.monotonic();old=build_simple_marked_chart('.');par=fmpq_mpoly_ctx.get(('r','t'));R,T=par.gens();a=[0,1,1,2,0,2,2,0,1,1,2,0];b=[0,1,0,1,1,0,1,0,1,0,0,1];pc=fmpq_mpoly_ctx.get(('k','tau'));ks,ts=S.symbols('k tau');F=GaussianMultivariateFunctionField(ks,ts);fc=F.context;zero,one=F.zero,F.one;plane=[];literal=[]
for j,v in enumerate(old['V']):
 dd={}
 for ex,c in v.den.to_dict().items():assert ex[1]==ex[2]==0;dd[(ex[0],ex[3])]=c
 den=par.from_dict(dd);groups={}
 for ex,c in v.real.to_dict().items():groups.setdefault((int(ex[1]),int(ex[2])),{})[(ex[0],ex[3])]=c
 row=[];lr=[]
 for key in[(1,0),(0,1),(0,0)]:
  dr=a[j]-(2 if key==(0,1)else 0);dt=(0 if key==(0,1)else 1)-b[j];shift=max(0,-dr);n=par.constant(0)
  for ex,c in groups.get(key,{}).items():assert ex[1]+dt>=0;n+=par.from_dict({(int(ex[0])+dr+shift,int(ex[1])+dt):c})
  d=den*R**shift;g=n.gcd(d);n//=g;d//=g;assert all(int(ex[0])%3==0 and int(ex[1])%2==0 for ex in n.monoms()+d.monoms()),(j,key,str(n),str(d));nn=pc.from_dict({(int(ex[0])//3,int(ex[1])//2):c for ex,c in n.to_dict().items()});dd=pc.from_dict({(int(ex[0])//3,int(ex[1])//2):c for ex,c in d.to_dict().items()});row.append(GaussianMultivariateFraction(F,fc.from_dict(nn.to_dict()),fc.constant(0),fc.from_dict(dd.to_dict()),True));lr.append({'n':str(nn),'d':str(dd)})
 plane.append(row);literal.append(lr)
assert plane[4]==[one,zero,zero]and plane[5]==[zero,one,zero]and plane[11]==[zero,zero,one];global9=[[plane[0][i]+2*plane[7][i]for i in range(3)]]+[plane[j]for j in[1,3,4,5,6,8,9,11]];lm=json.load(open('work/5900_conditional_parameter_module.json'));L=[[fmpq_mpoly(c,pc)for c in r['linear_coefficients']]for r in lm['targets']]
def asfield(p):return GaussianMultivariateFraction(F,fc.from_dict(p.to_dict()),fc.constant(0),fc.constant(1),False)
for row in L:
 for j in range(3):assert sum((asfield(p)*global9[i][j]for i,p in enumerate(row)),zero)==zero
six=json.load(open('work/5906_conditional_six_free_model.json'));sixplane=[global9[j]for j in six['free_indices']];cw=fmpq_mpoly_ctx.get(('S','F','W','k','tau'));SS,FF,WW,K,tau=cw.gens();z=cw.constant(0);qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'));aux=[]
for text in old['d']['quadrics']:
 pp=fmpq_mpoly(text,qc);terms=[]
 for (i,j,h,y,t),c in pp.to_dict().items():
  i,j,h,y,t=map(int,(i,j,h,y,t));terms.append((i,j,h,y,t,c,2*(j+h+y),t+2-j))
 mx=max(v[6]for v in terms);phase=min(v[7]for v in terms)%2;assert all((mx-v[6])%3==0 and(v[7]-phase)%2==0 for v in terms);p=z
 for i,j,h,y,t,c,rr,tt in terms:p+=c*SS**i*FF**j*WW**(2-i-j)*(2*K+1)**y*K**((mx-rr)//3)*tau**((tt-phase)//2)
 groups={}
 for ex,c in p.to_dict().items():groups.setdefault(ex[:3],{})[ex[3:]]=c
 g=pc.constant(0)
 for dd in groups.values():g=g.gcd(pc.from_dict(dd))
 if g:p//=cw.from_dict({(0,)*3+ex:c for ex,c in g.to_dict().items()})
 aux.append(p)
ss,ll,kk=S.symbols('tau lam k');mats=[]
for p in aux:
 M=S.zeros(3)
 for ex,c in p.to_dict().items():
  co=S.Rational(str(c))*kk**int(ex[3])*ss**int(ex[4])
  if 2 in ex[:3]:i=ex[:3].index(2);M[i,i]+=co
  else:ij=[i for i in range(3)if ex[i]];assert len(ij)==2;M[ij[0],ij[1]]+=co/2;M[ij[1],ij[0]]+=co/2
 mats.append(M)
determinant=S.factor((mats[1]+ll*mats[0]).det());assert determinant
D=fc.constant(1)
for row in sixplane:
 for p in row:D=D//D.gcd(p.den)*p.den
emb=[]
for row in sixplane:emb.append(sum((cw.from_dict({(0,0,0)+ex:c for ex,c in(p.real*(D//p.den)).to_dict().items()})*v for p,v in zip(row,[SS,FF,WW])),z))
ctx6=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'));pols=[];contents=[]
for text in six['quadrics']+six['Phi33']+[six['P']]:
 p=fmpq_mpoly(text,ctx6).compose(*(emb+[K,tau]));groups={}
 for ex,c in p.to_dict().items():groups.setdefault(ex[:3],{})[ex[3:]]=c
 g=pc.constant(0)
 for dd in groups.values():
  g=g.gcd(pc.from_dict(dd))
  if g==pc.constant(1):break
 if g:p//=cw.from_dict({(0,)*3+ex:c for ex,c in g.to_dict().items()})
 contents.append(str(g));pols.append(p)
out={'status':'EXACT_SIMPLE_MARKER_PLANE_IN_PILOT_SIX_SPACE_AND_AUX_CONICS_NOT_ORIGINAL_EXHAUSTION','original12_plane':literal,'global9_plane':[[{'n':str(p.real),'d':str(p.den)}for p in row]for row in global9],'all_three_pilot_linears_vanish_on_entire_simple_plane':True,'six_plane':[[{'n':str(p.real),'d':str(p.den)}for p in row]for row in sixplane],'six_plane_common_denominator':str(D),'six_plane_scaled_images':list(map(str,emb)),'auxiliary_conics':list(map(str,aux)),'conic_pencil_determinant':str(determinant),'plane_Q15':list(map(str,pols[:15])),'plane_Phi33':list(map(str,pols[15:48])),'plane_P':str(pols[48]),'removed_parameter_contents':contents,'seconds':time.monotonic()-st};Path('work/5910_simple_plane_in_global_and_six.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'pencil',determinant,'seconds',out['seconds'],flush=True)
