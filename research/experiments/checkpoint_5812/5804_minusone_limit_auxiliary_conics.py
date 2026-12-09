from pathlib import Path
import json,sys,time,itertools,functools
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code');from first_I_double_cubic_simple_marked_growth import build_simple_marked_chart
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
st=time.monotonic();m=build_simple_marked_chart('.');F=m['F'];fc=F.context;R,U,FF,T=[m[k]for k in['R','s','f','t']];s0=-(4*T*FF+1)/6+(R+1)*U;qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'));one=F.one;zero=F.zero;p=fc.gen(0)+1;lc=fmpq_mpoly_ctx.get(('u','f','t'));uu,ff,tt=lc.gens();zz=lc.constant(0)
def const(c):return GaussianMultivariateFraction(F,fc.constant(c),fc.constant(0),fc.constant(1),False)
def evaluate(q):
 out=zero
 for ex,c in fmpq_mpoly(q,qc).to_dict().items():
  v=const(c)
  for a,e in zip([s0,FF,1/(R*R),m['Y'],T],ex):
   if e:v*=a**int(e)
  out+=v
 return out
quads=list(map(evaluate,m['d']['quadrics']));operations=[]
def strip(v):
 count=0
 while v.real and not v.real%p:v=GaussianMultivariateFraction(F,v.real//p,fc.constant(0),v.den,True);count+=1
 return v,count

def specialize(v):
 def ev(q):
  out=zz
  for ex,c in q.to_dict().items():out+=c*(-1)**int(ex[0])*uu**int(ex[1])*ff**int(ex[2])*tt**int(ex[3])
  return out
 n,d=ev(v.real),ev(v.den);assert d and d.total_degree()==0;return n/fmpq(d.to_dict()[(0,0,0)])

def coeffrow(q):
 dd={}
 for ex,c in q.to_dict().items():dd.setdefault(ex[:2],{})[ex[2]]=c
 keys=[(2,0),(1,1),(1,0),(0,2),(0,1),(0,0)];return [fmpq_poly([v.get(j,0)for j in range(max(v,default=0)+1)])for v in[dd.get(k,{})for k in keys]]

def embed(v):return GaussianMultivariateFraction(F,fc.from_dict({(0,0,0,j):c for j,c in enumerate(v.coeffs())if c}),fc.constant(0),fc.constant(1),False)
for j in range(2):quads[j],count=strip(quads[j]);operations.append({'strip_row':j,'rplus1_power':count})
for repeat in range(6):
 lim=list(map(specialize,quads));A,B=map(coeffrow,lim);independent=any(a*d-b*c for a,b in zip(A,B)for c,d in zip(A,B))
 if independent:break
 k=min((i for i,a in enumerate(A)if a),key=lambda i:A[i].degree());quads[1]=embed(A[k])*quads[1]-embed(B[k])*quads[0];quads[1],count=strip(quads[1]);assert count;operations.append({'cross_row1_by_row0_coefficient':k,'rplus1_power':count})
else:raise AssertionError('QUADRIC_LIMIT_SPACE_NOT_REGULAR')
wc=fmpq_mpoly_ctx.get(('u','f','w','tau'));u,f,w,tau=wc.gens();z=wc.constant(0);weighted=[];contents=[];pc=fmpq_mpoly_ctx.get(('tau',))
for q in lim:
 out=z
 for ex,c in q.to_dict().items():
  i,j,k=map(int,ex);power=2-j+k;assert power>=0 and power%2==0;out+=c*u**i*f**j*w**(2-i-j)*tau**(power//2)
 groups={}
 for ex,c in out.to_dict().items():groups.setdefault(ex[:3],{})[(ex[3],)]=c
 g=pc.constant(0)
 for dd in groups.values():g=g.gcd(pc.from_dict(dd))
 if g:out//=wc.from_dict({(0,0,0)+ex:c for ex,c in g.to_dict().items()})
 contents.append(str(g));weighted.append(out)
ss,ll=S.symbols('tau lam');mats=[]
for q in weighted:
 M=S.zeros(3)
 for ex,c in q.to_dict().items():
  value=S.Rational(str(c))*ss**ex[3]
  if 2 in ex[:3]:i=ex[:3].index(2);M[i,i]+=value
  else:ix=[i for i in range(3)if ex[i]];M[ix[0],ix[1]]+=value/2;M[ix[1],ix[0]]+=value/2
 mats.append(M)
det=S.factor((mats[1]+ll*mats[0]).det());out={'status':'PASS_EXACT_TWO_DIMENSIONAL_QUADRIC_FLAT_LIMIT_AT_R_MINUSONE','r_local_operations':operations,'quadric_limits_original_u_f_t':list(map(str,lim)),'weighted_limit_quadrics':list(map(str,weighted)),'removed_tau_contents':contents,'conic_pencil_det':str(det),'source_conic_matrices':[[[str(c)for c in row]for row in M.tolist()]for M in mats],'seconds':time.monotonic()-st};Path('work/5804_minusone_limit_auxiliary_conics.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'operations',operations,'pencil',det,'seconds',out['seconds'],flush=True)
