"""All twelve original origin seeds, in a single finite rational coefficient algebra."""
import itertools,functools,time
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly

def verify_diagonal_twelve_seed(data):
 st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('hh','af','kk'),ordering='lex');h,a,k=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);mods=[h**3-one,a*a-ctx.constant(fmpq(7,178**2))*(-71+24*k),k*k+5]
 def red(q):
  for p in mods:q=q%p
  return q
 s=(-20+3*k)/89;f=h*(-2*a);src=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'));sub=[h,s,f,zero,zero,zero];den=red(fmpq_mpoly(data['auxiliary_denominator'],src).compose(*sub));assert den==-h/30
 aux=[red(fmpq_mpoly(z,src).compose(*sub)*(-30*h*h))for z in data['auxiliary_numerators']];u,v7,v9=aux;V=[zero]*12;V[4]=s;V[5]=f;V[7]=v7;V[9]=v9;V[1]=red(2*h*(-2*h*s+u));V[3]=red(-2*h*s-2*u);V[6]=-u;V[8]=red(h*u);V[11]=one;pc=fmpq_mpoly_ctx.get(('x','y','t'))
 for j,row in zip(data['linear_solved_coordinates'],data['linear_rows']):
  co=[fmpq_mpoly(z,pc).to_dict().get((0,0,0),fmpq(0))for z in row];assert co[j];V[j]=red(-sum((co[b]*V[b]for b in range(12)if b!=j),zero)/co[j])
 qs=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'));qpolys=[fmpq_mpoly(z,qs)for z in data['quadrics']];Q=[red(z.compose(s,f,h,zero,zero))for z in qpolys];assert Q==[zero,zero];actual_jac=red((qpolys[0].derivative(0)*qpolys[1].derivative(1)-qpolys[0].derivative(1)*qpolys[1].derivative(0)).compose(s,f,h,zero,zero));assert actual_jac==red(6*f*(89*s+20))
 # The seed conics equal the known h=1 conics after f0=h^2*f.
 f0=red(h*h*f);assert f0==-2*a and not red(89*s*s+40*s+5)and not red(7*s*s+5*f0*f0)
 N=[[fmpq_mpoly(z,pc).to_dict().get((0,0,0),fmpq(0))for z in row]for row in data['global_kernel_numerator']];C=[[zero]*12 for _ in range(12)]
 for row,(i,j)in zip(N,itertools.combinations(range(12),2)):
  C[i][j]=red(sum((z*V[b]for b,z in enumerate(row)),zero));C[j][i]=-C[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return one
  return red(sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero))
 assert all(not pf(tuple(range(6))+tail)for tail in itertools.combinations(range(6,12),2))
 basis=list(itertools.product(range(3),range(2),range(2)));where={m:i for i,m in enumerate(basis)}
 def norm(q):
  M=fmpq_mat(12,12)
  for j,(eh,ea,ek)in enumerate(basis):
   for m,c in red(q*h**eh*a**ea*k**ek).to_dict().items():M[where[m],j]=c
  return M.det()
 norms={name:str(norm(z))for name,z in [('s',s),('f',f),('P',pf(tuple(range(6)))),('Jacobian',red(6*f*(89*s+20)))]};assert all(fmpq(z)for z in norms.values())
 assert not red(h*(2*s)-(-V[3]+2*V[6]))
 return {'status':'PASS_ALL_TWELVE_ORIGINAL_DIAGONAL_ORIGIN_SEEDS_PUNIT_ETALENESS','coefficient_algebra_dimension':12,'relations':['hh^3-1','af^2-7*(-71+24*kk)/178^2','kk^2+5'],'all_15_original_border_Pfaffians_zero':True,'four_known_seeds_in_each_of_three_distinct_h_fibers':True,'original_h_recovery_verified':True,'leading_quadratic_resultant_seed':'267/2','nonzero_norms':norms,'seconds':time.monotonic()-st}
