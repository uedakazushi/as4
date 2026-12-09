from pathlib import Path
import json,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx
p=1009;pc=fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(12))+('x','y','t'));free=[i for i in range(12) if i not in [2,7,10]];nc=nmod_mpoly_ctx.get(tuple('z'+str(i) for i in range(9)),p,ordering='degrevlex');v=nc.gens();where={i:j for j,i in enumerate(free)};inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));polys=[]
for s in inp['known_six_quadrics']+[a['quadric'] for a in inp['records']]+[inp['reflected_quadric']]:
 a=nc.constant(0)
 for ex,c in fmpq_mpoly(s,pc).to_dict().items():
  if any(ex[i] for i in [2,7,10]):continue
  ee=tuple(ex[i] for i in free);a+=nc.from_dict({ee:int(c.numerator)*pow(int(c.denominator),-1,p)*2**ex[12]*3**ex[13]*7**ex[14]%p})
 polys.append(str(a))
lines=['ring r='+str(p)+',('+','.join('z'+str(i) for i in range(9))+'),dp;','option(redSB);','ideal I='+','.join(polys)+';','ideal G=std(I);','print("SIZE="+string(size(G)));','print("DIM="+string(dim(G)));','print("DEGREE="+string(mult(G)));','print(hilb(G,1));','write("work/4773_three_linear_section_basis.txt",G);','quit;'];Path('work/4773_three_linear_section_probe.sing').write_text('\n'.join(lines)+'\n')
