from pathlib import Path
import json,struct,itertools,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();d=json.load(open('work/5889_double_surface_conditional_model.json'));lm=json.load(open('work/5900_conditional_parameter_module.json'));pc=fmpq_mpoly_ctx.get(('k','tau'));k,tau=pc.gens();co=[fmpq_mpoly(p,pc)for p in lm['targets'][0]['linear_coefficients']];pv=7;D=co[pv];assert D==12*k*(k-1);free=[j for j in range(9)if j!=pv];cx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));wc=fmpq_mpoly_ctx.get(tuple('u'+str(i)for i in range(8))+('k','tau'));U=wc.gens()[:8];zero=wc.constant(0)
def emb(p):return wc.from_dict({(0,)*8+ex:c for ex,c in p.to_dict().items()})
images=[None]*9
for i,j in enumerate(free):images[j]=emb(D)*U[i]
images[pv]=-sum((emb(co[j])*U[free.index(j)]for j in free),zero)
def primitive(p):
 if not p:return p
 groups={}
 for ex,c in p.to_dict().items():groups.setdefault(ex[:8],{})[ex[8:]]=c
 g=pc.constant(0)
 for dd in groups.values():g=g.gcd(pc.from_dict(dd))
 if g:p//=emb(g)
 den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;gg=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/gg
Q=[primitive(fmpq_mpoly(p,cx).compose(*(images+list(wc.gens()[8:]))))for p in d['quadrics']];P=primitive(fmpq_mpoly(d['P'],cx).compose(*(images+list(wc.gens()[8:]))));L=[]
for row in lm['targets'][1:]:L.append(primitive(sum((emb(fmpq_mpoly(c,pc))*images[j]for j,c in enumerate(row['linear_coefficients'])),zero)))
sources=[q*U[i]*U[j]for q in Q for i in range(8)for j in range(i,8)];targets=[P*ll for ll in L];prime=1009;allrows=set();records=[];vectors=[];sizes=[];degrees=[]
for p in sources+targets:
 groups={};md=0
 for ex,c in p.to_dict().items():assert c.denominator==1;row=sum(int(e)<<(4*j)for j,e in enumerate(ex[:8]));groups.setdefault(row,{})[int(ex[8])|(int(ex[9])<<8)]=int(c);md=max(md,int(ex[8]+ex[9]));allrows.add(row)
 records.append(groups);sizes.append(len(p));degrees.append(md)
rows=sorted(allrows);assert len(rows)==330
for col in records:vectors.append([sum(c*pow(8,e&255,prime)*pow(9,(e>>8)&255,prime)for e,c in col.get(r,{}).items())%prime for r in rows])
order=sorted(range(540),key=lambda j:(degrees[j],sizes[j],len(records[j]),j));R,rank=nmod_mat([[vectors[j][i]for j in order]for i in range(330)],prime).rref();assert rank==304;selected=[order[next(j for j in range(540)if R[i,j])]for i in range(rank)]
for name,ids in[('all540',list(range(540))),('selected304',selected)]:
 path=Path('work/5954_eight_Q_'+name+'_two_PL.bin')
 with path.open('wb')as f:
  f.write(struct.pack('<IIII',0x4153344B,0,len(ids),2))
  for j in ids+[540,541]:
   col=records[j];f.write(struct.pack('<II',j,len(col)))
   for row,dd in sorted(col.items()):
    f.write(struct.pack('<QI',row,len(dd)))
    for ex,c in sorted(dd.items()):bs=str(c).encode();f.write(struct.pack('<II',ex,len(bs)));f.write(bs)
report={'status':'CONDITIONAL_ONE_FLAG_EIGHT_VARIABLE_Q_ONLY_PL_INPUT_NOT_NECESSITY_PROOF','flag':0,'pivot':pv,'free':free,'images':list(map(str,images)),'quadrics':list(map(str,Q)),'P':str(P),'remaining_linears':list(map(str,L)),'selected_Q_quadratic_columns':selected,'sources_all':540,'sources_selected':304,'all_degree4_rows':330,'seconds':time.monotonic()-st};Path('work/5954_one_flag_eight_Q_model.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
