"""Finite guide only: prune zero target weights, then choose source equations."""
import argparse,json,signal,time
from flint import fmpq,nmod_mat
from first_I_diagonal_quadratic_parent_rs_closed_field_matrix import build
from first_I_reflected_regular_points import ROOT

def run(case='t2_two'):
 st=time.monotonic();d=build(case);p=1009;N=d['N']//2;c1=d['minimal_coeff_c1'];roots=[s for s in range(p)if(s*s+c1*s+1)%p==0];support=set();last=None
 def ev(q,r):
  v=q(r);return int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)%p
 for sv in roots:
  for rv in [2,3,4]:
   signal.alarm(120);values=[ev(q,rv)for q in d['polys']];A=nmod_mat([[(values[d['matrixids'][2*i][2*j]]+sv*values[d['matrixids'][2*i+1][2*j]])%p for j in range(N)]for i in range(N)],p);T=nmod_mat([[(values[d['targetids'][2*i][h]]+sv*values[d['targetids'][2*i+1][h]])%p for h in range(2)]for i in range(N)],p)
   try:X=A.solve(T)
   except ZeroDivisionError:continue
   support.update(j for j in range(N)if any(X[j,h]for h in range(2)));last=A;print('FINITE_TARGET_SUPPORT',case,rv,sv,len(support),flush=True)
 assert last is not None;active=sorted(support);R,rk=nmod_mat([[int(last[i,j])for i in range(N)]for j in active],p).rref();assert rk==len(active);eq=[next(j for j in range(N)if R[i,j])for i in range(rk)];sel=json.load(open(ROOT/f'work/quadratic_parent_rs_closed_{case}_selector.json'));sel['status']='FINITE_TARGET_SUPPORT_PRUNED_CANDIDATE_SELECTOR_ONLY';sel['case']=case+'__support';sel['actual_original_Pf_index_phase_multiplier_variables']=[sel['actual_original_Pf_index_phase_multiplier_variables'][j]for j in active];sel['actual_phase_equations']=[sel['actual_phase_equations'][j]for j in eq];sel['source_field_dimension']=len(active);sel['QQ_regular_representation_dimension']=2*len(active);sel['seconds']=time.monotonic()-st;path=ROOT/f'work/quadratic_parent_rs_closed_{case}__support_selector.json';path.write_text(json.dumps(sel,indent=2)+'\n');signal.alarm(0);print('FINITE_PRUNED_SELECTOR',path,len(active),time.monotonic()-st,flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--case',default='t2_two');a=ap.parse_args();run(a.case)
