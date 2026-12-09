from pathlib import Path
exec(Path('work/5733_double_tau_small_membership_build.py').read_text())
from flint import fmpq_poly
raw=m['normalized_Q']+[m['normalized_sources'][1170+i]for i in ixs]+[m['normalized_P']];pc=fmpq_mpoly_ctx.get(('tau',));contents=[];E=fmpq_poly([1])
for p,expected in zip(raw,rr):
 p=p.compose(*images);groups={}
 for ex,c in p.to_dict().items():groups.setdefault(ex[:7],{})[(ex[7],)]=c
 g=pc.constant(0)
 for dd in groups.values():g=g.gcd(pc.from_dict(dd))
 gp=fmpq_poly([g.to_dict().get((i,),0)for i in range(max(0,g.degrees()[0])+1)]);contents.append(list(map(str,gp.coeffs())))
 if gp:E=E//E.gcd(gp)*gp
 if p:
  gg=cx.from_dict({(0,)*7+ex:c for ex,c in g.to_dict().items()});pp=p//gg;ex=next(iter(expected.to_dict()));scale=pp.to_dict()[ex]/expected.to_dict()[ex];assert pp==expected*scale
linear=lines;LC=[]
for p in linear:
 vec=[fmpq_poly([])for j in range(7)]
 for ex,c in p.to_dict().items():
  assert sum(ex[:7])==1;j=next(i for i in range(7)if ex[i]);vec[j]+=fmpq_poly([0]*ex[7]+[c])
 LC.append(vec)
LM=nmod_mat([[int(v(9).numerator)%1009*pow(int(v(9).denominator)%1009,-1,1009)%1009 for v in row]for row in LC],1009);LR,lr=LM.rref();assert lr==4;pv=[next(j for j in range(7)if LR[i,j])for i in range(4)];Gamma=fmpq_poly([])
for perm in itertools.permutations(range(4)):
 sign=(-1)**sum(perm[i]>perm[j]for i in range(4)for j in range(i+1,4));term=fmpq_poly([sign])
 for i in range(4):term*=LC[i][pv[perm[i]]]
 Gamma+=term
assert Gamma;E=E//E.gcd(Gamma)*Gamma
for source in [json.load(open('work/5743_small_numerator_proposal.json'))['D_coefficients'],['0','-196413','-200788','26080']]:
 p=fmpq_poly([fmpq(v)for v in source]);E=E//E.gcd(p)*p
_,fac=E.factor();out={'status':'EXACT_FINITE_EXCEPTION_SET_FOR_SECOND_LINEAR_NECESSITY_NOT_YET_COVERED','all31_parameter_contents':contents,'four_global_plane_ann_targets':list(map(str,linear)),'selected_four_by_four_minor_columns':pv,'selected_four_by_four_minor':list(map(str,Gamma.coeffs())),'factors':[{'coefficients':list(map(str,p.coeffs())),'multiplicity':int(e),'degree':p.degree()}for p,e in fac],'degree_with_multiplicities':E.degree(),'all_raw_vs_normalized_source_coefficients_recomputed':True,'seconds':time.monotonic()-st};Path('work/5761_second_linear_closed_exception_factors.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'factors',[(p.degree(),e,list(map(str,p.coeffs()))if p.degree()<3 else'')for p,e in fac],time.monotonic()-st,flush=True)
