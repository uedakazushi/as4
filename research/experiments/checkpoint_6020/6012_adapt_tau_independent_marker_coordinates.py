from pathlib import Path
import json,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();old=json.load(open('work/5889_double_surface_conditional_model.json'));eight=json.load(open('work/5954_one_flag_eight_Q_model.json'));meta=json.load(open('work/5900_conditional_parameter_module.json'));ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));vc=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(9))+('k','tau'));pc=fmpq_mpoly_ctx.get(('k','tau'));ec=fmpq_mpoly_ctx.get(tuple('u'+str(i)for i in range(8))+('k','tau'));V=vc.gens()[:9];k,tau=vc.gens()[9:];z=vc.constant(0)
def embed(p):return vc.from_dict({(0,)*9+e:c for e,c in p.to_dict().items()})
A=[[fmpq_mpoly(p,pc)for p in meta['targets'][0]['linear_coefficients']]]
for text in eight['remaining_linears']:
 row=[pc.constant(0)for _ in range(9)]
 for ex,c in fmpq_mpoly(text,ec).to_dict().items():assert sum(ex[:8])==1;j=eight['free'][next(j for j in range(8)if ex[j])];row[j]+=pc.from_dict({ex[8:]:c})
 A.append(row)
D=A[0][7];assert D==12*pc.gen(0)*(pc.gen(0)-1);free=[0,3,4,5,6,8];images=[None]*9
for i,j in enumerate(free):images[j]=embed(D)*V[3+i]
for i,pivot in[(1,1),(2,2)]:
 assert all(not A[i][j]for j in[7,3-i]);E=A[i][pivot];images[pivot]=embed(D//E)*(V[i]-sum((embed(A[i][j])*V[3+free.index(j)]for j in free),z))
assert not A[0][1]and not A[0][2];images[7]=V[0]-sum((embed(A[0][j])*V[3+free.index(j)]for j in free),z)
for i,row in enumerate(A):assert sum((embed(a)*im for a,im in zip(row,images)),z)==embed(D)*V[i]
def primitive(p):
 groups={}
 for e,c in p.to_dict().items():groups.setdefault(e[:9],{})[e[9:]]=c
 g=pc.constant(0)
 for dd in groups.values():g=g.gcd(pc.from_dict(dd))
 assert g;p//=embed(g);den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;num=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/num,str(g)
polys=[];contents=[]
for text in old['quadrics']+[old['P']]:
 p=fmpq_mpoly(text,ctx).compose(*(images+[k,tau]));p,g=primitive(p);polys.append(p);contents.append(g)
report={'status':'INVERTIBLE_A0_AND_TWO_TAU_INDEPENDENT_COORDINATES_NO_VANISHING_ASSUMED','images':list(map(str,images)),'rows':[list(map(str,row))for row in A],'common_D':str(D),'quadrics':list(map(str,polys[:15])),'P':str(polys[15]),'parameter_contents':contents,'profile':[{'terms':len(p),'parameter_degrees':list(map(int,p.degrees()[9:]))}for p in polys],'seconds':time.monotonic()-st};Path('work/6012_tau_independent_marker_coordinate_model.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'Qterms',sum(len(p)for p in polys[:15]),'Pterms',len(polys[15]),'degrees',report['profile'],'seconds',report['seconds'],flush=True)
