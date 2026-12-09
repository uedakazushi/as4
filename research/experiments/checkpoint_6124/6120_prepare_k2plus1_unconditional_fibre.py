from pathlib import Path
import json,time,math,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
start=time.monotonic();source=Path('work/5889_build_double_surface_global_split_model.py').read_text();prefix=source.split(';ks,ts=')[0];assert 'pols=[descend(p)'in prefix
ns={'__name__':'unconditional_fixed_fibre'};exec(compile(prefix,'5889_unconditional_prefix','exec'),ns)
Q=[ns['descend'](p)for p in ns['Q']];Phi=[ns['descend'](ns['pf'](tuple(ix)))for ix in itertools.combinations(range(12),8)];P=ns['descend'](ns['P']);L=[ns['descend'](p)for p in ns['L']]
ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('i',));ii=ctx.gen(12)
def specialize(p):
 out=ctx.constant(0)
 for ex,c in p.to_dict().items():
  # k=i, tau=2, with i²=-1 reduced natively.
  power=int(ex[12]);value=c*2**int(ex[13])*(-1)**((power//2)%2)
  out+=ctx.from_dict({tuple(map(int,ex[:12]))+(power%2,):value})
 if not out:return out
 clear=math.lcm(*(int(c.denominator)for c in out.to_dict().values()));out*=clear;g=math.gcd(*(abs(int(c))for c in out.to_dict().values()));return out/g
Q=list(map(specialize,Q));Phi=list(map(specialize,Phi));P=specialize(P);L=list(map(specialize,L));assert P
report={'status':'EXACT_QQ_I_UNCONDITIONAL_K2PLUS1_FIBRE_PREPARED_NOT_CLASSIFICATION','coefficient_field':'QQ(i), i²=-1, k=i,tau=2; conjugation gives k=-i','quadrics':list(map(str,Q)),'original_all495_Pf8':list(map(str,Phi)),'P':str(P),'construction_linears':list(map(str,L)),'scope':'Full original12top coordinates, NO constructionL imposed. Fresh originalglobalC andall495Pf8 computed before double-root descent. Only algebraicnonzero constants removed per polynomial.','seconds':time.monotonic()-start}
Path('work/6120_k2plus1_unconditional_fibre.json').write_text(json.dumps(report,indent=2)+'\n')
for characteristic in [1013,0]:
 if characteristic:
  def totext(p):
   terms=[]
   for ex,c in p.to_dict().items():
    co=int(c.numerator)*pow(int(c.denominator)%1013,-1,1013)*pow(45,int(ex[12]),1013)%1013
    if co:terms.append(str(co)+''.join('*z'+str(j)+('^'+str(e)if e!=1 else'')for j,e in enumerate(ex[:12])if e))
   return'+'.join(terms)or'0'
  ring='ring R=1013,(zz,'+','.join('z'+str(j)for j in range(12))+'),dp;\n'
 else:
  totext=str;ring='ring R=(0,i),(zz,'+','.join('z'+str(j)for j in range(12))+'),dp;\nminpoly=i^2+1;\n'
 text=ring+'option(redSB);\nideal I='+',\n'.join(totext(p)for p in Q+Phi if p)+',\n1-zz*('+totext(P)+');\nideal G=slimgb(I);\nprint("FULL_ORIGINAL_K2PLUS1_SIZE");size(G);\nG;\nquit;\n'
 Path('work/6120_k2plus1_unconditional_'+str(characteristic)+'.sing').write_text(text)
print(report['status'],'Qterms',list(map(len,Q)),'Pfmax',max(map(len,Phi)),'Pterms',len(P),'seconds',report['seconds'],flush=True)
