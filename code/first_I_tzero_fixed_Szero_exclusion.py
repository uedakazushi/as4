"""Fresh original-kernel fixed-locus exclusion on v4=0, over the entire t=0 plane."""
from pathlib import Path
import json,itertools,functools,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly

def verify_fixed_Szero_exclusion(root):
 st=time.monotonic();root=Path(root);family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());qd=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text())
 ctx=fmpq_mpoly_ctx.get(('A','H','C','D','w','x','y'));A,H,C,D,w,x,y=ctx.gens();zero=ctx.constant(0);V=[zero,A,zero,2*C-2*H,zero,zero,C,zero,D,zero,zero,w]
 pc=fmpq_mpoly_ctx.get(('x','y','t'));vc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'))
 def parameter(text):return sum((co*x**int(a)*y**int(b)for(a,b,t),co in fmpq_mpoly(text,pc).to_dict().items()if not t),zero)
 N=[[parameter(c)for c in row]for row in family['global_kernel_numerator']]
 # At t=0 all three L rows involve only the opposite eigenspace and hence vanish here.
 for row in family['linear_rows']:assert sum((parameter(c)*v for c,v in zip(row,V)),zero)==zero
 texts=qd['known_six_quadrics']+[r['quadric']for r in qd['records']]+[qd['reflected_quadric']]
 Q=[fmpq_mpoly(text.replace('**','^'),vc).compose(*V,x,y,zero)for text in texts];assert len(Q)==15
 M=[[zero]*12 for _ in range(12)]
 for row,(a,b)in zip(N,itertools.combinations(range(12),2)):M[a][b]=sum((c*v for c,v in zip(row,V)),zero);M[b][a]=-M[a][b]
 @functools.cache
 def pf(ix):
  if not ix:return ctx.constant(1)
  return sum(((-1)**(j+1)*M[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
 P=pf(tuple(range(6)));Phi=pf(tuple(range(8)))
 assert Q[10]==-8*A*H
 assert 3*Q[3]-2*Q[12]+fmpq(3,2)*Q[13]==4*H*(H+C)
 # H=0 branch: two exact identities force A=0, then P=0 at geometric points.
 i0=[A,zero,C,D,w,x,y];q0=[q.compose(*i0)for q in Q];p0=P.compose(*i0)
 assert q0[1]==2*C*(A+2*D)
 assert q0[9]-fmpq(3,2)*q0[8]-y*q0[1]/4==A*A
 assert p0.compose(zero,zero,C,D,w,x,y)==2*C*D*(D*y-w)
 assert q0[1].compose(zero,zero,C,D,w,x,y)==4*C*D
 # H != 0: projectively normalize H=1. The preceding identities give A=0,C=-1.
 cc=fmpq_mpoly_ctx.get(('d','i','y','w','x'));d,i,Y,W,X=cc.gens();one=cc.constant(1);zz=cc.constant(0);unit=d*i-1
 def red(q):return divmod(q,unit)[1]
 im=[zz,one,-one,d,W,X,Y];qq=[q.compose(*im)for q in Q]
 assert qq[3]==2*d*X-6
 assert qq[7]==fmpq(4,3)*(W-X-d*Y/2-d*d/2)
 # d*x=3 makes d a unit. No exceptional value of the nonzero parameter d is omitted.
 im2=[zz,one,-one,d,3*i+d*Y/2+d*d/2,3*i,Y]
 p2=red(P.compose(*im2));q11=red(Q[11].compose(*im2));T18=-d**3+d*d*Y-18;T2=-d**3+d*d*Y-2
 assert p2==-2*T18 and red(2*d*d*q11+T18*T2)==zz
 # P != 0 and Q11=0 force T2=0, hence y=d+2/d^2,w=d^2+4/d.
 im3=[zz,one,-one,d,d*d+4*i,3*i,d+2*i*i]
 assert red(P.compose(*im3))==32
 assert red(Phi.compose(*im3))==-8
 # The positive eigenvalue is impossible already from the original principal Pfaffian.
 full=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y'));gg=full.gens();fx,fy=gg[-2:];fz=full.constant(0);eps=[1,-1,1,-1,-1,1,-1,1,-1,1,1,-1]
 def fp(text):return sum((co*fx**int(a)*fy**int(b)for(a,b,t),co in fmpq_mpoly(text,pc).to_dict().items()if not t),fz)
 MM=[[fz]*6 for _ in range(6)]
 for row,(a,b)in zip(family['global_kernel_numerator'],itertools.combinations(range(12),2)):
  if b<6:MM[a][b]=sum((fp(c)*gg[k]for k,c in enumerate(row)),fz);MM[b][a]=-MM[a][b]
 @functools.cache
 def pf_full(ix):
  if not ix:return full.constant(1)
  return sum(((-1)**(j+1)*MM[ix[0]][ix[j]]*pf_full(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),fz)
 PP=pf_full(tuple(range(6)));assert PP
 assert all(__import__('math').prod(eps[j]**m[j]for j in range(12))==-1 for m in PP.monoms())
 return {'status':'PASS_ORIGINAL_ENTIRE_TZERO_FIXED_SZERO_PUNIT_EMPTY_AND_POSITIVE_EIGENVALUE_EMPTY',
 'original_Q15_P_and_Phi01234567_rebuilt':True,'no_Gamma_or_coefficient_exception_hypothesis':True,
 'H_zero_identity_A_square_and_CD_zero_forces_P_zero':True,'H_unit_normalization_then_d_unit_without_extra_poles':True,
 'H_unit_Q11_factorization':'2*d^2*Q11=-T18*T2; P=-2*T18',
 'H_unit_final_original_border_Pfaffian':-8,'positive_top_eigenvalue_Pfaffian_weight':-1,
 'projectively_g_fixed_Punit_original_candidates_must_have_v4_nonzero':True,
 'all_g_fixed_AS_classes_by_pinned_737':'F_u, u in k* minus {delta,delta^2}, Aut Gm x mu2',
 'nonfixed_locus_or_global_AS4_classified':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st}
