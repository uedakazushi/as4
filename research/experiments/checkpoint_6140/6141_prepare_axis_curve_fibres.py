from pathlib import Path
import json,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
start=time.monotonic();src=Path('work/5889_build_double_surface_global_split_model.py').read_text();ns={'__name__':'axis_original_fibre'};exec(compile(src.split(';ks,ts=')[0],'5889_unconditional_prefix','exec'),ns)
spec=json.load(open('work/5875_double_surface_extra_Pf_selection.json'));pols=ns['pols'][:30]+[ns['descend'](ns['pf'](tuple(ix)))for ix in spec['extra_Pf_subsets']]+[ns['pols'][-1]];assert len(pols)==49
ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12)));records=[]
for kvalue,label in [(fmpq(-2),'xzero'),(fmpq(-1,2),'yzero')]:
 tau=(kvalue+1)**2/kvalue
 def specialize(p):
  out=ctx.constant(0)
  for ex,c in p.to_dict().items():out+=ctx.from_dict({tuple(map(int,ex[:12])):c*kvalue**int(ex[12])*tau**int(ex[13])})
  if not out:return out
  out*=math.lcm(*(int(c.denominator)for c in out.to_dict().values()));g=math.gcd(*(abs(int(c))for c in out.to_dict().values()));return out/g
 values=list(map(specialize,pols));Q=values[:15];Phi=values[15:48];P=values[-1];L=list(map(specialize,ns['lines']))
 report={'status':'EXACT_UNCONDITIONAL_AXIS_FIBRE_ORIGINAL_Q15_PF33_P_PREPARED_NOT_CLASSIFICATION','k':str(kvalue),'tau':str(tau),'quadrics':list(map(str,Q)),'original_Pf33':list(map(str,Phi)),'P':str(P),'construction_linears':list(map(str,L)),'P_identically_zero_on_original12frame':not bool(P),'scope':'Original12coordinateframe, NO constructionL or additionalB imposed. r,T units, onlynonzeroconstantcontents removed. Source15Q+33originalPf necessary; algebraicclosurefullcoefficientfibres withinfixedglobalN/Punitchart.','seconds':time.monotonic()-start}
 Path('work/6141_axis_'+label+'_fibre.json').write_text(json.dumps(report,indent=2)+'\n')
 for characteristic in [1009,0]:
  if not P:continue
  text='ring R='+str(characteristic)+',(zz,'+','.join('z'+str(i)for i in range(12))+'),dp;\noption(redSB);\nideal I='+',\n'.join(str(p)for p in Q+Phi if p)+',\n1-zz*('+str(P)+');\nideal G=slimgb(I);\nprint("AXIS_'+label+'_ORIGINAL_SIZE");size(G);\nG;\nquit;\n'
  Path('work/6141_axis_'+label+'_'+str(characteristic)+'.sing').write_text(text)
 records.append({'fibre':label,'k':str(kvalue),'tau':str(tau),'Pzero':not bool(P),'Qterms':list(map(len,Q)),'Pfmax':max(map(len,Phi))})
Path('work/6141_axis_fibre_preparation.json').write_text(json.dumps({'records':records,'seconds':time.monotonic()-start},indent=2)+'\n');print(records,'seconds',time.monotonic()-start,flush=True)
