from pathlib import Path
import json,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_mpoly_ctx,fmpz_mpoly,nmod_mat
start=time.monotonic();s=json.load(open('work/6085_five_resonant_curve_linear_necessities.json'));assert s['status']=='PASS_NATIVE_FIVE_P_LINEAR_NECESSITIES_ON_ORIGINAL_RESONANT_DOUBLE_CURVE';old=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k',));pc=fmpq_mpoly_ctx.get(('k',));new=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(4))+('k',));Z=list(new.gens()[:4]);K=new.gen(4);zero=new.constant(0);D=pc.constant(1)
for r in s['five_linear_forms']:
 for n,d in r['solved_coefficients']:
  p=fmpq_mpoly(d,pc);D=D//D.gcd(p)*p
def embed(p):return new.from_dict({(0,)*4+tuple(map(int,e)):c for e,c in p.to_dict().items()})
images=[None]*9
for b,z in zip(s['free_w_indices'],Z):images[b]=embed(D)*z
for r in s['five_linear_forms']:
 images[r['dependent_w_index']]=sum((embed(fmpq_mpoly(n,pc)*(D//fmpq_mpoly(d,pc)))*z for (n,d),z in zip(r['solved_coefficients'],Z)),zero)
for row in s['five_linear_forms']:
 value=sum((embed(fmpq_mpoly(c,pc))*img for c,img in zip(row['primitive_polynomial_linear_coefficients'],images)),zero)
 assert not value,('FIVE_PRIMITIVE_ROW_EMBEDDING_MISMATCH',row['dependent_w_index'])
param2=fmpq_mpoly_ctx.get(('k','tau'))
for row in json.load(open('work/5900_conditional_parameter_module.json'))['targets']:
 pcoef=[fmpq_mpoly(c,param2)for c in row['linear_coefficients']];M=max([int(e[1])for p in pcoef for e in p.to_dict()]+[0]);kap=pc.gen(0)
 cs=[sum((c*kap**(int(e[0])+M-int(e[1]))*(kap+1)**(2*int(e[1]))for e,c in p.to_dict().items()),pc.constant(0))for p in pcoef]
 assert not sum((embed(c)*img for c,img in zip(cs,images)),zero),'OLD_A_NOT_ZERO_ON_FIVE_LINEAR_SPACE'
contents=[]
def restrict(text):
 p=fmpq_mpoly(text,old).compose(*(images+[K]))
 if not p:contents.append('0');return p
 groups={}
 for ex,c in p.to_dict().items():groups.setdefault(tuple(map(int,ex[:4])),{})[(int(ex[4]),)]=c
 g=pc.constant(0)
 for dd in groups.values():g=g.gcd(pc.from_dict(dd))
 contents.append(str(g));p//=embed(g);clear=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=clear;content=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/content
base=json.load(open('work/6077_resonant_double_low_frame_model.json'));Q=[restrict(t)for t in base['quadrics']];Phi=[restrict(t)for t in base['original_Pf33']];P=restrict(base['P']);assert P
report={'status':'EXACT_ORIGINAL_RESONANT_CURVE_FOUR_SPACE_AFTER_PROVED_FIVE_P_LINEAR_NECESSITIES','coefficient_field':'QQ(k)','curve':'tau=(k+1)^2/k','free_w_indices':s['free_w_indices'],'embedding_common_denominator':str(D),'embedding_w9':list(map(str,images)),'quadrics':list(map(str,Q)),'Pf33':list(map(str,Phi)),'P':str(P),'five_primitive_rows_compose_zero':True,'old_A0_A1_A2_compose_zero':True,'removed_nonzero_parameter_contents':contents,'seconds':time.monotonic()-start};Path('work/6086_resonant_curve_four_space.json').write_text(json.dumps(report,indent=2)+'\n')
for prime in[1009,0]:
 text='ring R=('+str(prime)+',k),(zz,z0,z1,z2,z3),dp;\noption(redSB);\nideal I='+',\n'.join(str(p)for p in Q+Phi if p)+',\n1-zz*('+str(P)+');\nideal G=slimgb(I);\nprint("RESONANT_FOUR_SPACE_SIZE");size(G);\nG;\nquit;\n';Path('work/6086_resonant_four_space_'+str(prime)+'.sing').write_text(text)
print(report['status'],'Qterms',[len(p)for p in Q],'Pfmax',max(map(len,Phi)),'Pterms',len(P),'seconds',report['seconds'],flush=True)
