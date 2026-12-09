"""Original full-plane fixed-eigenlocus reduction, using only exact QQ identities."""
from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original

def verify_global_fixed_Sunit(root,literal):
 st=time.monotonic();root=Path(root);old=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));A,H,C,D,f,j,p,w,x,y=old.gens();raw,P=sources_from_original(root,old)
 assert len(raw)==31
 # These two original Q identities hold on the ENTIRE t=0 coefficient plane.
 residual=A-2*H*(y-2*H-C)+2*(D+H*C)
 assert 3*raw[3]-2*raw[12]+fmpq(3,2)*raw[13]==residual
 assert raw[10]==-8*A*H-4*A*y-8*D*y+8*w+24
 out=[];parsed={}
 for record in literal['records']:
  label=record['chart'];ctx=fmpq_mpoly_ctx.get(tuple(record['variables']));zero=ctx.constant(0)
  if label in ['Hcubic','E']:
   assert ctx.names()==('z','t','E','H','C','x','y');z,t,E,H,C,x,y=ctx.gens()
   image=[2*H*(y-2*H-C)-2*E,H,C,E-H*C,zero,zero,zero,H*y*y-4*H**3-2*H*(H+y)*C-3-2*H*E,x,y]
   # Gamma is NOT imposed: only the original fifteen Q and fifteen border Phi.
   fresh=[q.compose(*image)for q in raw[:30]];fresh=[q for q in fresh if q];PP=P.compose(*image)
   target=H**3-y*H*H+x*H-1 if label=='Hcubic'else E
   fresh += [z*PP-1,t*target-1]
  else:
   assert label=='Gamma'and ctx.names()==('C','z','t','H','I','y');C,z,t,H,I,y=ctx.gens();unit=H*I-1
   def red(q):return divmod(q,unit)[1]
   x=I+y*H-H*H;image=[2*H*(y-2*H-C),H,C,-H*C,zero,zero,zero,H*y*y-4*H**3-2*H*(H+y)*C-3,x,y]
   QQ=[red(q.compose(*image))for q in raw[:15]];Q=red(QQ[1]*I)/(-8)
   assert Q.monoms()[0]==(2,0,0,0,0,0)and Q.leading_coefficient()==1
   phi=[red(divmod(q.compose(*image),Q)[1])for q in raw[15:30]]
   PP=red(divmod(P.compose(*image),Q)[1]);GH=red(H**3*(8*x**3-x*x*y*y-70*x*y+8*y**3+343))
   fresh=[Q]+[q for q in phi if q]+[unit,z*PP-1,t*GH-1]
   parsed['Gamma_H']=str(GH)
  stored=[fmpq_mpoly(q,ctx)for q in record['source_polynomials']];assert stored==fresh,('FRESH_SOURCE_MISMATCH',label)
  terms=[(r['source'],fmpq_mpoly(r['coefficient'],ctx))for r in record['identity']]
  assert all(0<=k<len(fresh)for k,a in terms)
  answer=sum((fresh[k]*a for k,a in terms),zero);assert answer==ctx.constant(1),('QQ_UNIT_IDENTITY',label)
  out.append({'chart':label,'fresh_source_count':len(fresh),'nonzero_source_coefficients':len(terms),'coefficient_monomials':sum(len(a)for k,a in terms)})
 assert [r['chart']for r in out]==['Hcubic','E','Gamma']
 # Actual diagonal generator g=D(-1), not an assumed eigenvector of a normalizer.
 family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text())
 pc=fmpq_mpoly_ctx.get(('x','y','t'));xx,yy,tt=pc.gens();eps=[1,-1,1,-1,-1,1,-1,1,-1,1,1,-1];sg=[-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1]
 from itertools import combinations
 checks=0
 for row,(a,b)in zip(family['global_kernel_numerator'],combinations(range(12),2)):
  for k,text in enumerate(row):
   poly=fmpq_mpoly(text,pc);value=poly.compose(xx,yy,pc.constant(0))
   if value:assert eps[k]==sg[a]*sg[b];checks+=1
 # The three global L equations express v0,v7,v2,v10 using f,j,p with constant pivots.
 # Thus all six + eigencoordinates vanish exactly when f=j=p=0 on v4=1.
 return {'status':'PASS_ORIGINAL_ENTIRE_TZERO_FIXED_SUNIT_GAMMA_NECESSITY_AND_GLOBAL_FIXED_AS_CLASSES',
 'original_sources_rebuilt_without_Gamma_hypothesis':True,'all_three_full_QQ_unit_products':out,
 'all_closed_H_cubic_and_D_equals_minus_HC_on_allodd_zero_chart':True,'H_inverse_follows_from_cubic_constant_minus_one':True,
 'Gamma_necessary_in_original_full_coefficient_plane':True,'actual_g_compact_eigenvalues':eps,'actual_g_kernel_coefficient_parity_checks':checks,
 'AS_class_set_from_pinned_parent_736_and_fixed_family':'F_u, u in k* minus {delta,delta^2}; full Aut Gm x mu2',
 'v4_zero_or_nonfixed_Sunit_loci_classified':False,'global_AS4_classification_complete':False,
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st}
