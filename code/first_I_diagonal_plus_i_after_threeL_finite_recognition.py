"""Finite guide for recognition after the now-proved original ThreeL.

Uses actual full seven C, E/M=0, beta=1, Punit and all fifteen
Schur8Pf. No charzero/allclosed conclusion from this finite GB.
"""
import argparse,functools,itertools,json,resource,signal,time
from flint import fmpq,nmod_mat,nmod_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive
SOURCE='certificates/first_I_diagonal_general_quadratic_parent_J_quotient_global_polynomial_seven_and_full495_source.json.gz'
def run(rv=2,sv=4):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));p=1009;assert rv*sv*(sv-1)*(sv+1)*(rv*rv*sv-1)*(rv*rv*sv+1)*(rv*rv*sv+3)%p;src=archive(SOURCE)['fresh_original_threeL_even_odd_reduction_to_two_targets']
 def ev(co):
  assert not co['imag']
  def pol(row):return sum(int(fmpq(c).numerator)%p*pow(int(fmpq(c).denominator)%p,-1,p)%p*pow(rv,m[0],p)*pow(sv,m[1],p)for m,c in row)%p
  return pol(co['real'])*pow(pol(co['den']),-1,p)%p
 E=[ev(c)for c in src['actual_polynomial_original_L_components'][0]];M=[ev(c)for c in src['actual_polynomial_original_L_components'][2]];C=[[[ev(c)for c in co]for co in row]for row in src['actual_polynomial_C']];A=nmod_mat([E+[0],M+[0],[0]*6+[1,1]],p);R,rk=A.rref();assert rk==3;piv=[next(j for j in range(8)if R[i,j])for i in range(rk)];assert max(piv)<7;free=[j for j in range(7)if j not in piv];assert len(free)==4;ctx=nmod_mpoly_ctx.get(names=tuple('x'+str(i)for i in range(4)),modulus=p);xs=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);z=[zero]*7
 for j,k in enumerate(free):z[k]=xs[j]
 for i,k in enumerate(piv):z[k]=ctx.constant(int(R[i,7]))-sum((int(R[i,j])*z[j]for j in free),zero)
 assert z[6]==one;CC=[[sum((a*v for a,v in zip(co,z)),zero)for co in row]for row in C];products=0
 @functools.lru_cache(None)
 def pf(ids):
  nonlocal products
  if not ids:return one
  total=zero
  for k in range(1,len(ids)):
   products+=1;assert products<=1000000;term=CC[ids[0]][ids[k]]*pf(ids[1:k]+ids[k+1:]);total+=term if k%2 else-term
  assert len(total.to_dict())<=100000;return total
 P=pf(tuple(range(6)));F=[pf(tuple(range(6))+(a,b))for a,b in itertools.combinations(range(6,12),2)];tag=f'r{rv}_s{sv}';program='ring R=1009,(aux,x0,x1,x2,x3),dp;short=0;ideal I='+','.join(str(f)for f in F)+',aux*('+str(P)+')-1;option(redSB);ideal G=std(I);print("FINITE_RECOGNITION_GB_BEGIN");print("VDIM");vdim(G);print("DIM");dim(G);G;print("FINITE_RECOGNITION_GB_END");quit;\n';path=ROOT/f'work/plus_i_after_threeL_recognition_{tag}.sing';path.write_text(program);out={'status':'FINITE_ORIGINAL_THREEL_PLUS_PARENT_P_BETA_UNIT_RECOGNITION_INPUT_ONLY','p':p,'r':rv,'s':sv,'phase_rref_pivots':piv,'free_phase_columns':free,'actual_phase_affine_map':list(map(str,z)),'actual_C_after_threeL_beta1':[[str(c)for c in row]for row in CC],'actual_mainP':str(P),'actual_fifteen_Schur8Pf':list(map(str,F)),'necessaryPf_products':products,'program':str(path.relative_to(ROOT)),'seconds':time.monotonic()-st};(ROOT/f'work/plus_i_after_threeL_recognition_{tag}.json').write_text(json.dumps(out,indent=2)+'\n');signal.alarm(0);print('FINITE_RECOGNITION_INPUT',tag,'Pfproducts',products,'Fterms',list(map(lambda f:len(f.to_dict()),F)),'seconds',time.monotonic()-st,flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--r',type=int,default=2);ap.add_argument('--s',type=int,default=4);a=ap.parse_args();run(a.r,a.s)
