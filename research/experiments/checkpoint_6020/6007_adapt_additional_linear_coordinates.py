from pathlib import Path
import json,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();old=json.load(open('work/5889_double_surface_conditional_model.json'));meta=json.load(open('work/5900_conditional_parameter_module.json'));ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));vc=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(9))+('k','tau'));pc=fmpq_mpoly_ctx.get(('k','tau'));V=vc.gens()[:9];k,tau=vc.gens()[9:];z=vc.constant(0)
def embed(p):return vc.from_dict({(0,)*9+e:c for e,c in fmpq_mpoly(p,pc).to_dict().items()})
D=embed(meta['targets'][0]['denominator']);A=[[embed(p)for p in t['linear_coefficients']]for t in meta['targets']];Ds=[embed(t['denominator'])for t in meta['targets']]
def primitive(p):
 groups={}
 for e,c in p.to_dict().items():groups.setdefault(e[:9],{})[e[9:]]=c
 g=pc.constant(0)
 for d in groups.values():g=g.gcd(pc.from_dict(d))
 assert g;p//=embed(str(g));den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;num=math.gcd(*(abs(int(c))for c in p.to_dict().values()));p/=num
 return p,str(g)
out=[]
for mode in ['actual_A','normalized_A']:
 images=[None]*9
 for j in range(3,9):images[j]=D*V[j]
 for i in range(3):images[i]=(D//Ds[i])*((V[i]if mode=='actual_A'else Ds[i]*V[i])-sum((A[i][j]*V[j]for j in range(3,9)),z))
 for i in range(3):assert sum((A[i][j]*images[j]for j in range(9)),z)==D*(V[i]if mode=='actual_A'else Ds[i]*V[i])
 polys=[];contents=[]
 for s in old['quadrics']+[old['P']]:
  p=fmpq_mpoly(s,ctx).compose(*(images+[k,tau]));p,g=primitive(p);polys.append(p);contents.append(g)
 record={'mode':mode,'status':'INVERTIBLE_COORDINATE_CHANGE_ONLY_NO_A_VANISHING_ASSUMED','embedding_images':list(map(str,images)),'common_D':str(D),'quadrics':list(map(str,polys[:15])),'P':str(polys[15]),'parameter_contents':contents,'profile':[{'terms':len(p),'parameter_degrees':list(map(int,p.degrees()[9:]))}for p in polys]};out.append(record);print(mode,'Qterms',sum(len(p)for p in polys[:15]),'Pterms',len(polys[15]),'degrees',record['profile'],flush=True)
Path('work/6007_adapted_additional_coordinate_models.json').write_text(json.dumps({'status':'EXACT_INVERTIBLE_COORDINATE_MODELS_NO_NECESSITY_PROOF','records':out,'seconds':time.monotonic()-st},indent=2)+'\n')
