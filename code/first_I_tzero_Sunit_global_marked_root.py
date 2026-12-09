"""Original Sunit marked-root necessity on the closed coefficient open.

Fresh odd minors select an alternate marked root. A source-bound QQ
coefficient identity and one cleared original border Pfaffian exclude it.
"""
from pathlib import Path
import time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original

def verify_Sunit_global_marked_root(root,literal):
 st=time.monotonic();old=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));A,H,C,D,f,j,p,w,x,y=old.gens();raw,P=sources_from_original(root,old)
 assert len(raw)==31
 assert 3*raw[3]-2*raw[12]+fmpq(3,2)*raw[13]==A-2*H*(y-2*H-C)+2*(D+H*C)
 assert raw[10]==-8*A*H-4*A*y-8*D*y+8*w+24
 cc=fmpq_mpoly_ctx.get(('f','j','p','E','H','C','x','y'));f,j,p,E,H,C,x,y=cc.gens();z=cc.constant(0);o=cc.constant(1)
 AA=2*H*(y-2*H-C)-2*E;DD=E-H*C;ww=H*y*y-4*H**3-2*H*(H+y)*C-3-2*H*E
 qs=[q.compose(AA,H,C,DD,f,j,p,ww,x,y)for q in raw[:30]];ids=[0,2,4,5,6,14]
 def odd_rows(qs,gens):
  f,j,p,*rest=gens;zero=f-f;one=zero+1
  M=[]
  for k in ids:
   q=qs[k];assert all(sum(ex[:3])==1 for ex in q.monoms())
   row=[q.compose(one,zero,zero,*rest),q.compose(zero,one,zero,*rest),q.compose(zero,zero,one,*rest)]
   assert q==sum((a*v for a,v in zip(row,[f,j,p])),zero);M.append(row)
  return M
 M=odd_rows(qs,cc.gens())
 def det3(a,b,c):return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
 B=H+C;T=E+2*H*H+H*C-H*y;hc=H**3-y*H*H+x*H-1;K1=B*T+1;K2=T+B*(B-y)+x
 assert det3(M[0],M[1],M[2])==4*(x*y-1)*hc*K1
 assert det3(M[0],M[1],M[3])==8*(x*y-1)*hc*K2
 # The alternate branch, parameterized without h or coefficient denominators.
 bc=fmpq_mpoly_ctx.get(('f','j','p','I','B','H','y'));f,j,p,I,B,H,y=bc.gens();z=bc.constant(0);o=bc.constant(1);unit=B*I-1
 red=lambda q:divmod(q,unit)[1]
 x=I+B*y-B*B;C=B-H;D=-I-2*H*B+H*y;A=2*I;w=H*(2*I-2*B*y+y*y)-3
 alt=[red(q.compose(A,H,C,D,f,j,p,w,x,y))for q in raw[:30]]
 ee=-I-H*H-H*B+H*y
 shifted=[f,j,p,ee,H,C,x,y]
 assert alt==[red(q.compose(*shifted))for q in qs]
 hc=red(H**3-y*H*H+x*H-1);R3=B*B*H+B*H*H-B*H*y+1;K=B**4-2*B**3*y+B*B*y*y-4*B
 assert red(hc-(H-B)*R3*I)==z
 assert red(x*y-1-(y-B)*(B*B*y+1)*I)==z
 assert red(x-B*y+(B**3-1)*I)==z
 delta=red(x*x*y*y-4*x**3-4*y**3+18*x*y-27)
 assert red(B**4*delta-K*(2*B**3-B*B*y+1)**2)==z
 M=odd_rows(alt,bc.gens());a,b=M[0],M[1]
 cross=[red(a[1]*b[2]-a[2]*b[1]),red(a[2]*b[0]-a[0]*b[2]),red(a[0]*b[1]-a[1]*b[0])]
 Nf=B*B*H-B*H*y+2;Nj=B**3+B*B*H-2*B*B*y-B*H*y+B*y*y-2;Np=B+2*H-y;Nv=[Nf,B*Nj,-2*B*Np]
 assert all(red(v+2*(B-H)*(B*B*y+1)*I*I*n)==z for v,n in zip(cross,Nv))
 assert 2*B*Nf-B*B*(B-y)*Np+K==z
 # The entire possible odd kernel is one-dimensional since K is nonzero.
 mc=fmpq_mpoly_ctx.get(('t','I','B','H','y'));t,I,B,H,y=mc.gens();z=mc.constant(0);unit=B*I-1;red=lambda q:divmod(q,unit)[1]
 Nf=B*B*H-B*H*y+2;Nj=B**3+B*B*H-2*B*B*y-B*H*y+B*y*y-2;Np=B+2*H-y
 images=[t*Nf,t*B*Nj,-2*t*B*Np,I,B,H,y];model=[red(q.compose(*images))for q in alt];K=B**4-2*B**3*y+B*B*y*y-4*B;L=K*t*t+1
 assert all(not model[k]for k in ids)
 def clear_I(poly):
  if not poly:return 0,poly
  n=max(ex[1]for ex in poly.monoms());out=z
  for ex,c in poly.to_dict().items():ee=list(ex);ee[2]+=n-ee[1];ee[1]=0;out+=mc.from_dict({tuple(ee):c})
  assert red(B**n*poly-out)==z
  return n,out
 coeff=[];coeff_ids=[]
 for k,q in enumerate(model[:15]):
  if not q:continue
  n,qq=clear_I(q);g,rem=divmod(qq,L);assert not rem and all(ex[0]==ex[1]==0 for ex in g.monoms());coeff.append(g);coeff_ids.append(k)
 assert coeff_ids==[1,3,7,8,9,11,12,13]
 lc=fmpq_mpoly_ctx.get(tuple(literal['variables']));zz,BB,HH,yy=lc.gens();zero=lc.constant(0)
 fresh=[q.compose(zero,zero,BB,HH,yy)for q in coeff]+[zz*(BB**3-1)-1]
 assert fresh==[fmpq_mpoly(q,lc)for q in literal['sources']]
 target=BB*BB*HH+BB*HH*HH-BB*HH*yy+1;assert target==fmpq_mpoly(literal['target'],lc)
 weights=[(r['source'],fmpq_mpoly(r['coefficient'],lc))for r in literal['identity']]
 assert sum((fresh[k]*q for k,q in weights),zero)==target
 # Telescope the original Phi_7 after t^2=-1/K; no numerical remainder is used.
 phi=model[15+7];num=z;quot=z
 for ex,c in phi.to_dict().items():
  n=ex[0]//2;assert n<=2;ee=(ex[0]%2,)+ex[1:];base=mc.from_dict({ee:c});num+=base*(-1)**n*K**(2-n)
  quot+=base*K**(2-n)*sum(((K*t*t)**(n-1-b)*(-1)**b for b in range(n)),z)
 num=red(num);assert red(K*K*phi-num-L*quot)==z
 power,cleared=clear_I(num);R3=B*B*H+B*H*H-B*H*y+1;K0=B**3-2*B*B*y+B*y*y-4
 expected=-8*B*(B**3-1)*R3*t*(B-H)**2*K0**2*(B-y)**3
 assert cleared==expected
 return {'status':'PASS_ORIGINAL_SUNIT_GLOBAL_MARKED_H_CUBIC_ON_XY_DIAGONAL_AND_DISC_COMPLEMENT','all_original_sources_rebuilt_without_Gamma':True,'odd_linear_rows':ids,'two_original_3minors_exact':True,'alternate_root_and_full_odd_kernel_source_binding':True,'discriminant_unit_implies_odd_kernel_rank_two':True,'eight_original_even_Q_common_factor':'K*t²+1','QQ_coefficient_identity_sources':len(fresh),'QQ_coefficient_identity_monomials':sum(len(q)for k,q in weights),'Phi7_exact_telescope_and_nonzero_unit_factorization':True,'Phi7_Laurent_clearing_B_power':int(power),'independent_audit':'pending','novelty':'unsearched','full_AS4_complete':False,'seconds':time.monotonic()-st}
