from pathlib import Path
import json,struct,runpy,time,math,itertools
from flint import fmpq,fmpq_mpoly_ctx
st=time.monotonic();m=runpy.run_path('work/5889_build_double_surface_global_split_model.py');m['descend'].__globals__['z']=m['cx'].constant(0);wc=m['wc'];W=wc.gens()[:9];pc=fmpq_mpoly_ctx.get(('k','tau'));spec=json.load(open('work/5875_double_surface_extra_Pf_selection.json'));extras=[];contents=[]
def primitive(p):
 if not p:return p
 den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/g
for ix in spec['extra_Pf_subsets']:
 p=m['descend'](m['pf'](tuple(ix)));p=p.compose(*(m['images']+list(wc.gens()[9:])));groups={}
 for ex,c in p.to_dict().items():groups.setdefault(ex[:9],{})[ex[9:]]=c
 g=pc.constant(0)
 for dd in groups.values():
  g=g.gcd(pc.from_dict(dd))
  if g==pc.constant(1):break
 contents.append(str(g))
 if g:p//=wc.from_dict({(0,)*9+ex:c for ex,c in g.to_dict().items()})
 extras.append(primitive(p))
pols=list(map(primitive,m['restricted']));
for characteristic in[1009,0]:
 text='ring R=('+str(characteristic)+',k,tau),(zz,'+','.join('w'+str(i)for i in range(9))+'),dp;\noption(redSB);\nideal I='+',\n'.join(str(p)for p in pols[:30]+extras if p)+';\npoly P='+str(pols[30])+';\nideal J=I,1-zz*P;\nideal G=slimgb(J);\nprint("SAT33_SIZE");size(G);\nfor(int i=1;i<=size(G);i++){if(deg(G[i])<=1){print("LINEAR_"+string(i));G[i];}}\nquit;\n';Path('work/5894_double_surface_33Pf_'+str(characteristic)+'.sing').write_text(text)
sources=[q*W[i]*W[j]for q in pols[:15]for i in range(9)for j in range(i,9)]+pols[15:30]+extras;targets=[pols[30]*w for w in W];assert len(sources)==708;records=[];terms=0;path=Path('work/5894_double_surface_conditional_708_plus9.bin')
with path.open('wb')as f:
 f.write(struct.pack('<IIII',0x4153344B,0,len(sources),len(targets)))
 for index,p in enumerate(sources+targets):
  key=index if index<708 else 2000+index-708;groups={}
  for ex,c in p.to_dict().items():assert sum(ex[:9])==4 and c.denominator==1;row=sum(int(e)<<(4*j)for j,e in enumerate(ex[:9]));packed=int(ex[9])|(int(ex[10])<<8);groups.setdefault(row,{})[packed]=int(c)
  f.write(struct.pack('<II',key,len(groups)))
  for row,dd in sorted(groups.items()):
   f.write(struct.pack('<QI',row,len(dd)))
   for packed,c in sorted(dd.items()):co=str(c).encode();f.write(struct.pack('<II',packed,len(co)));f.write(co);terms+=1
out={'status':'EXACT_CONDITIONAL_THREE_L_DOUBLE_SURFACE_708_SOURCES_NINE_PL_TARGETS_EXPORTED_NOT_MEMBERSHIP_PROOF','source_count':708,'target_count':9,'all_degree4_monomials':495,'source_scheme':'675Q*quadratic+15borderPhi+18additional ORIGINAL Pf8','extra_original_Pf_indices':spec['extra_Pf_indices'],'extra_parameter_contents':contents,'all_integer_terms':terms,'bytes':path.stat().st_size,'seconds':time.monotonic()-st};Path('work/5894_double_surface_conditional_source_report.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
