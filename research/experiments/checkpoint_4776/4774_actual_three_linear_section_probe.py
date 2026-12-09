from pathlib import Path
import json
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mat
p=1009;pc=fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(12))+('x','y','t'));cc=fmpq_mpoly_ctx.get(('x','y','t'));free=[0,1,3,4,5,6,8,9,11];nc=nmod_mpoly_ctx.get(tuple('z'+str(i) for i in range(9)),p,ordering='degrevlex');v=nc.gens();model=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'))
def ev(s):
 a=fmpq_mpoly(s,cc);return sum(int(c.numerator)*pow(int(c.denominator),-1,p)*2**e[0]*3**e[1]*7**e[2] for e,c in a.to_dict().items())%p
L=nmod_mat([[ev(s) for s in row] for row in model['linear_rows']],p);G=nmod_mat(12,3,p);G[0,0]=-pow(2,-1,p);G[2,0]=1;G[7,0]=pow(4,-1,p);G[2,1]=3*pow(2,-1,p);G[10,2]=1;I=nmod_mat(12,12,p)
for i in range(12):I[i,i]=1
P=I-G*L;B=nmod_mat([[P[i,j] for j in free] for i in range(12)],p);assert L*B==nmod_mat(3,9,p);images=[sum((int(B[i,j])*v[j] for j in range(9)),nc.constant(0)) for i in range(12)];inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));polys=[]
for s in inp['known_six_quadrics']+[a['quadric'] for a in inp['records']]+[inp['reflected_quadric']]:
 a=nc.constant(0)
 for ex,c in fmpq_mpoly(s,pc).to_dict().items():
  term=nc.constant(int(c.numerator)*pow(int(c.denominator),-1,p)*2**ex[12]*3**ex[13]*7**ex[14]%p)
  for i in range(12):
   if ex[i]:term*=images[i]**ex[i]
  a+=term
 polys.append(str(a))
lines=['ring r='+str(p)+',('+','.join('z'+str(i) for i in range(9))+'),dp;','option(redSB);','ideal I='+','.join(polys)+';','ideal G=std(I);','print("SIZE="+string(size(G)));','print("DIM="+string(dim(G)));','print("DEGREE="+string(mult(G)));','print(hilb(G,1));','write("work/4774_actual_three_linear_section_basis.txt",G);','quit;'];Path('work/4774_actual_three_linear_section_probe.sing').write_text('\n'.join(lines)+'\n');Path('work/4773_coordinate_plane_is_not_actual_threeL.json').write_text(json.dumps({'correction':'4773 imposed v2=v7=v10=0, which is a coordinate plane and is NOT the actual family three-linear locus. It was a mistaken interpretation of the adapted coordinate decomposition. Actual L rows are dense and original family input linear_rows; 4774 uses exact original projection B=(I-GL)E as parent663. 709 generic-height proof uses its separate fixed random section and is unaffected.'},indent=2)+'\n')
