"""Alternate actual source basis: finite guide, never a charzero proof."""
import argparse,itertools,json,signal,time
from flint import nmod_mat
from first_I_diagonal_quadratic_parent_rs_closed_field_matrix import build
from first_I_reflected_regular_points import ROOT

def run(case='t2_25over6',variant='reverse'):
 st=time.monotonic();d=build(case);get=d['get_original_field_Pf_coefficient'];p=1009;c1=d['minimal_coeff_c1'];sv=next(s for s in range(p)if(s*s+c1*s+1)%p==0);rv=3;phasek=d['field_metadata']['target_phase_multiplier'];deg=4+int(phasek>=0);mons=[tuple(w.count(i)for i in range(7))for w in itertools.combinations_with_replacement(range(7),deg)];m4=[tuple(w.count(i)for i in range(7))for w in itertools.combinations_with_replacement(range(7),4)];index={m:j for j,m in enumerate(mons)}
 def ev(q):v=q(rv);return int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)%p
 values={};degree={}
 for i in range(495):
  signal.alarm(120);row=[get(i,m)for m in m4];values[i]=[(ev(a)+sv*ev(b))%p for a,b in row];degree[i]=max(max(a.degree(),b.degree())for a,b in row)
 order=list(reversed(range(495)))if variant=='reverse'else sorted(range(495),key=lambda i:(degree[i],i));variables=[[i,-1]for i in order]if phasek<0 else[[i,k]for k in[6,5,4,3,2,1,0]for i in order];rows=[]
 for i,k in variables:
  if k<0:rows.append(values[i]);continue
  row=[0]*len(mons)
  for m,v in zip(m4,values[i]):row[index[tuple(a+int(j==k)for j,a in enumerate(m))]]=v
  rows.append(row)
 assert len(rows)*len(mons)<=2000000;signal.alarm(120);R,rk=nmod_mat(rows,p).transpose().rref();chosen=[next(j for j in range(len(variables))if R[i,j])for i in range(rk)];assert rk==d['N']//2;basis=[rows[j]for j in chosen];B,rk2=nmod_mat(basis,p).rref();eq=[next(j for j in range(len(mons))if B[i,j])for i in range(rk2)];assert rk2==rk;sel=json.load(open(ROOT/f'work/quadratic_parent_rs_closed_{case}_selector.json'));sel['status']='FINITE_ALTERNATE_SOURCE_BASIS_CANDIDATE_ONLY';sel['case']=case+'__'+variant;sel['actual_original_Pf_index_phase_multiplier_variables']=[variables[j]for j in chosen];sel['actual_phase_equations']=[list(mons[j])for j in eq];sel['r_point']=rv;sel['s_point']=sv;sel['selection_priority']=variant+';phase6first';sel['seconds']=time.monotonic()-st;path=ROOT/f"work/quadratic_parent_rs_closed_{sel['case']}_selector.json";path.write_text(json.dumps(sel,indent=2)+'\n');signal.alarm(0);print('FINITE_ALTERNATE_SELECTOR',path,rk,time.monotonic()-st,flush=True)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--case',default='t2_25over6');ap.add_argument('--variant',default='reverse');a=ap.parse_args();run(a.case,a.variant)
