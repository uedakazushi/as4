"""Actual generator J preserves the ORIGINAL n1 threeL zero space.

Use the constant originalC free projection,not constructedfamily
invariance. All792source/36L/9involution coefficients are replayed.
Nativepolynomial24000/40000bit/100kterms/1mproducts;120s/600s/2GiB.
"""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mpoly,fmpq_mpoly_ctx,fmpq_mat
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');ctx=fmpq_mpoly_ctx.get(('x','y','t'));z=fmpq_poly([]);o=fmpq_poly([1]);pairs=list(itertools.combinations(range(12),2));free=[0,1,2,3,4,5,6,7,9,10,12,13];products=0
 def dec(text):
  out={}
  for m,v in fmpq_mpoly(text,ctx).to_dict().items():out[m[2]]=out.get(m[2],fmpq(0))+v
  return fmpq_poly([out.get(j,0)for j in range(max(out,default=-1)+1)])
 K=[[dec(c)for c in row]for row in s['global_kernel_numerator']];L=[[dec(c)for c in row]for row in s['linear_rows']];assert all(K[j][h]==int(i==h)for i,j in enumerate(free)for h in range(12));Z=[[fmpq(0)]*12 for i in range(12)]
 for j,i,c in[(0,3,1),(1,1,1),(2,4,-1),(3,0,1),(4,2,-1),(5,2,1),(5,4,1),(5,5,1)]:Z[i][j]=fmpq(c)
 anti=list(itertools.combinations(range(4),2))
 for j,(a,b)in enumerate(anti):Z[6+anti.index((3-b,3-a))][6+j]=-1
 assert fmpq_mat([row[:6]for row in Z[:6]]).det()==1
 def mul(c,d):
  nonlocal products
  products+=1;assert products<=1000000;v=c*d;assert v.degree()<=24000 and len(v.coeffs())<=100000;assert all(abs(int(x.numerator)).bit_length()<=40000 and int(x.denominator).bit_length()<=40000 for x in v.coeffs());return v
 C=[[[z for h in range(12)]for j in range(12)]for i in range(12)]
 for (i,j),row in zip(pairs,K):C[i][j]=row;C[j][i]=[-c for c in row]
 transformed=[[[sum((mul(C[a][b][h],fmpq_poly([Z[i][a]*Z[j][b]]))for a,b in itertools.product(range(12),repeat=2)if Z[i][a]and Z[j][b]and C[a][b][h]),z)for h in range(12)]for j in range(12)]for i in range(12)];TJ=[transformed[pairs[j][0]][pairs[j][1]]for j in free]
 assert all(transformed[a][b][h]==sum((mul(K[j][k],TJ[k][h])for k in range(12)if K[j][k]and TJ[k][h]),z)for j,(a,b)in enumerate(pairs)for h in range(12));LJ=[[sum((mul(L[i][j],TJ[j][h])for j in range(12)if L[i][j]and TJ[j][h]),z)for h in range(12)]for i in range(3)];N=[]
 for row in LJ:
  a1=row[2]/fmpq(2,3);a2=row[10];a0=(row[5]-mul(a1,L[1][5])-mul(a2,L[2][5]))/(-4);N.append([a0,a1,a2])
 assert all(LJ[i][j]==sum((mul(N[i][k],L[k][j])for k in range(3)),z)for i,j in itertools.product(range(3),range(12)));assert all(sum((mul(N[i][k],N[k][j])for k in range(3)),z)==int(i==j)for i,j in itertools.product(range(3),repeat=2))
 pack=lambda row:[list(map(str,c.coeffs()))for c in row];out={'status':'EXACT_ACTUAL_N1_GENERATOR_J_PRESERVES_ORIGINAL_THREEL_BY_POLYNOMIAL_UNIT_INVOLUTION','actual_original_phase_J_matrix':list(map(pack,TJ)),'actual_original_threeL_J_matrix':list(map(pack,N)),'all792_original_source_J_coefficients_exact':True,'all36_original_L_J_coefficients_exact':True,'all9_L_J_involution_coefficients_exact_identity':True,'actual_symmetric_U6_J_determinant':'1','allclosed_n1_no_additional_parameter_gates':True,'native_products':products,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_n1_actual_J_threeL_unit_action.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'N',out['actual_original_threeL_J_matrix'],'seconds',time.monotonic()-st,'products',products,flush=True);return out

if __name__=='__main__':run()
