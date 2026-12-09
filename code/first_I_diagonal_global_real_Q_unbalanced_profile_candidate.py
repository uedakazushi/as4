"""Alternative degree-balanced rational reconstruction from EXISTING512 grid.
No new points or larger cap. Test denominator/numerator unequaldegrees
while total interpolation bound stays511. Candidate only;fullnative proof
stillmandatory.2mcells/120sstage/600swhole/2GiB.
"""
import argparse,resource,signal,time
from flint import nmod_mat,nmod_poly
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive

def run(transposed=False):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));name='global_real_Q_transposed_interpolation'if transposed else'global_real_Q_interpolation';path=f'work/{name}/work/quadratic_parent_rs_modular_evaluation_grid_prime1000000007_points512.json.gz';g=archive(path);p=g['p'];points=g['points'];M=len(points);assert M==512;Y=nmod_mat(g['Y'],p);N=Y.ncols()//2;assert Y.nrows()*Y.ncols()<=2000000;V=nmod_mat([[pow(x,k,p)for k in range(M)]for x in points],p);Vi=V.inv();H=nmod_poly([1],p)
 for x in points:H*=nmod_poly([-x,1],p)
 Z=Y*nmod_mat([[(j%23+1),pow(j+2,2,p),int(j==0),int(j==Y.ncols()-1)]for j in range(Y.ncols())],p);P=Vi*Z;probe=nmod_poly([int(P[k,0])for k in range(M)],p);attempts=[]
 for delta in[8,16,24,32,48,64,-8,-16,-24,-32,-48,-64]:
  signal.alarm(120);nb=(M-1+delta)//2;db=M-1-nb;r0,r1=H,probe;t0,t1=nmod_poly([],p),nmod_poly([1],p)
  while r1 and r1.degree()>nb:q,rr=divmod(r0,r1);r0,r1=r1,rr;t0,t1=t1,t0-q*t1
  if not r1 or not t1 or t1.degree()>db:attempts.append([delta,'degree_failure']);continue
  gg=r1.gcd(t1);Q=t1//gg;Q*=pow(int(Q[Q.degree()]),-1,p);D=nmod_mat([[int(Q(x))if i==j else 0 for j in range(M)]for i,x in enumerate(points)],p);test=Vi*(D*Z);ok=all(not test[k,j]for k in range(nb+1,M)for j in range(4));attempts.append([delta,int(Q.degree()),ok]);print('UNBALANCED_EXISTING512',transposed,delta,'qdeg',Q.degree(),'numcap',nb,'fourprobe',ok,'seconds',time.monotonic()-st,flush=True)
  if not ok:continue
  num=Vi*(D*Y);ok=all(not num[k,j]for k in range(nb+1,M)for j in range(2*N));print('UNBALANCED_ALL_WEIGHT_COLUMNS',ok,flush=True)
  if not ok:continue
  nd=max(k for k in range(nb+1)if any(num[k,j]for j in range(2*N)));out={'status':'UNBALANCED_EXISTING512_GRID_RATIONAL_CANDIDATE_ONLY','p':p,'points':points,'dimension':N,'common_denominator_degree':int(Q.degree()),'numerator_degree':nd,'actual_common_q_coefficients_mod_p':list(map(int,Q.coeffs())),'actual_numerator_coefficient_rows_mod_p':[[int(num[k,j])for j in range(2*N)]for k in range(nd+1)],'variables':g['variables'],'pinned_inputs':g['pinned_inputs'],'degree_difference':delta,'seconds':time.monotonic()-st};write_new_archive(ROOT/f'work/global_real_Q_{"transposed_"if transposed else""}unbalanced_profile_p1000000007_M512.json.gz',out);signal.alarm(0);return out
 signal.alarm(0);print('NO_UNBALANCED_CANDIDATE_WITH_SAME512_BOUND',transposed,attempts,'seconds',time.monotonic()-st,flush=True);return None
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--transposed',action='store_true');a=ap.parse_args();run(a.transposed)
