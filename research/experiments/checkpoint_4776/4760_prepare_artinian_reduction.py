from pathlib import Path
import json,random
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx
p=1009;pc=fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(12))+('x','y','t'));nc=nmod_mpoly_ctx.get(tuple('z'+str(i) for i in range(9)),p,ordering='degrevlex');v=list(nc.gens());rnd=random.Random(4760);coeff=[[rnd.randrange(-3,4) for j in range(9)] for i in range(3)];images=[sum((coeff[i][j]*v[j] for j in range(9)),nc.constant(0)) for i in range(3)]+v;par=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));Q=[fmpq_mpoly(s,pc) for s in par['known_six_quadrics']+[a['quadric'] for a in par['records']]+[par['reflected_quadric']]];polys=[]
for q in Q:
 a=nc.constant(0)
 for ex,c in q.to_dict().items():
  term=nc.constant(int(c.numerator)*pow(int(c.denominator),-1,p)*2**ex[12]*3**ex[13]*7**ex[14]%p)
  for i in range(12):
   if ex[i]:term*=images[i]**ex[i]
  a+=term
 polys.append(str(a))
record={'prime':p,'point':[2,3,7],'v0_v1_v2_images_on_z0_to_z8':coeff,'quotient_quadric_polynomials':polys};Path('work/4760_artinian_reduction_input.json').write_text(json.dumps(record,indent=2)+'\n');lines=['ring r='+str(p)+',('+','.join('z'+str(i) for i in range(9))+'),dp;','option(redSB);','ideal I='+','.join(polys)+';','int tm=timer;','ideal G=std(I);','print("GBSIZE="+string(size(G)));','print("DIM="+string(dim(G)));','print("VDIM="+string(vdim(G)));','print("TIME="+string(timer-tm));','print(hilb(G,1));','write("work/4760_artinian_basis.txt",G);','matrix L=lift(I,G);','if(I*L!=G){ERROR("MEMBERSHIP_FAILURE");}','write("work/4760_artinian_membership.txt",L);','quit;'];Path('work/4760_artinian_reduction.sing').write_text('\n'.join(lines)+'\n');print(record['prime'],coeff)
