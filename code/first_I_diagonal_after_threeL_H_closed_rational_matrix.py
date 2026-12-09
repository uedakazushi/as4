"""Actual closed6t2=25 QQ[s]/(s2-98s+1)[r] P*ell/m unit-lift candidate."""
import argparse,hashlib,itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive

def build(epsilon=1,variant='forward'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));fixed=archive('research_inputs/first_I_diagonal_after_threeL_original_Q_cover_and_adapted_Pf15_integer_source.json.gz');Q=fixed['records']['verified_cover_unit_primitive'];F=fixed['records']['verified_Pf15_P'];c1=-98;powers=[(1,0),(0,1)]
 for b in range(2,101):a,c=powers[-1];powers.append((-c,a-c1*c))
 def red(row,triple=False):
  dd=[{},{}]
  for item in row:
   a,b,c=item if triple else(item[0][0],item[0][1],item[1]);assert 0<=a<=100 and 0<=b<=100;c=fmpq(c)
   for part in range(2):dd[part][a]=dd[part].get(a,fmpq(0))+c*powers[b][part]
  return tuple(fmpq_poly([dd[part].get(j,0)for j in range(max(dd[part],default=-1)+1)])for part in range(2))
 def add(A,B):return(A[0]+B[0],A[1]+B[1])
 def mul_y(A):
  a,b=A;k=fmpq(epsilon,10);return(k*(a-b),k*(a+(1-c1)*b))
 def text(A):return '('+str(A[0]).replace('x','r')+')+s*('+str(A[1]).replace('x','r')+')'
 m2=[tuple(v.count(i)for i in range(5))for v in itertools.combinations_with_replacement(range(5),2)];m4=[tuple(v.count(i)for i in range(5))for v in itertools.combinations_with_replacement(range(5),4)];index={m:i for i,m in enumerate(m4)};columns=[];labels=[]
 for i,row in enumerate(Q['actual_original15Q_polynomial_both_y_components']):
  q=[add(red(pair[0]),mul_y(red(pair[1])))for pair in row]
  for mon in m2:columns.append({index[tuple(a+b for a,b in zip(m,mon))]:value for m,value in zip(m2,q)if any(value)});labels.append(['Q',i,list(mon)])
 for i,row in enumerate(F['actual_unit_normalized_Pf_rows']):columns.append({index[tuple(m)]:red(co,True)for m,co in row});labels.append(['Pf',i])
 targets=[{},{}]
 for m,co in F['actual_unit_normalized_mainP']:
  for h,k in enumerate([3,4]):mon=tuple(a+int(j==k)for j,a in enumerate(m));targets[h][index[mon]]=red(co,True)
 p=1009;roots=[v for v in range(p)if(v*v+c1*v+1)%p==0];N0=len(columns);assert N0==240
 def evscalar(v):return int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)%p
 def evpair(pair,rv,sv):return(evscalar(pair[0](rv))+sv*evscalar(pair[1](rv)))%p
 priority=list(range(240))if variant=='forward'else list(reversed(range(240)))
 zz=(fmpq_poly([]),fmpq_poly([]));initial=[[evpair(col.get(i,zz),2,roots[0])for i in range(70)]for col in columns];RR,rank=nmod_mat([initial[i]for i in priority],p).transpose().rref();chosen=[priority[next(j for j in range(240)if RR[i,j])]for i in range(rank)];B,rk=nmod_mat([initial[j]for j in chosen],p).rref();eq=[next(j for j in range(70)if B[i,j])for i in range(rk)];assert rank==rk and rank<=70
 aug=[nmod_mat([initial[j]for j in chosen]+[[evpair(tar.get(i,zz),2,roots[0])for i in range(70)]],p).rank()for tar in targets];assert aug==[rank,rank],('closedfieldphase4membershipfails',rank,aug)
 support=set()
 for rv,sv in itertools.product([2,3,4],roots):
  AA=nmod_mat([[evpair(columns[j].get(i,zz),rv,sv)for j in chosen]for i in eq],p);TT=nmod_mat([[evpair(tar.get(i,zz),rv,sv)for tar in targets]for i in eq],p)
  try:X=AA.solve(TT)
  except ZeroDivisionError:continue
  support.update(j for j in range(rank)if any(X[j,h]for h in range(2)))
 selected=[chosen[j]for j in sorted(support)];R,rk=nmod_mat([initial[j]for j in selected],p).rref();eq=[next(j for j in range(70)if R[i,j])for i in range(rk)];assert rk==len(selected);N=rk;assert N*N<=2000000
 pairs=[];lookup={}
 def pid(pair):
  key=tuple(map(str,pair))
  if key not in lookup:lookup[key]=len(pairs);pairs.append(pair)
  return lookup[key]
 matrixids=[[pid(columns[j].get(i,zz))for j in selected]for i in eq];targetids=[[pid(tar.get(i,zz))for tar in targets]for i in eq];sources=['certificates/first_I_diagonal_after_threeL_constant_determinant48_constructed_recognition_coordinates.json.gz','research_inputs/first_I_diagonal_after_threeL_original_Q_cover_and_adapted_Pf15_integer_source.json.gz'];pins={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest()for name in sources};meta={'status':'EXACT_CLOSED_H_FIELD_MATRIX_ENTRIES_FINITE_SELECTED_INDICES_NOT_IDENTITY','epsilon':epsilon,'variant':variant,'minimal_polynomial':[1,-98,1],'full_source_rank':rank,'source_augmented_ranks':aug,'N':N,'actual_source_column_indices':selected,'actual_source_labels':[labels[j]for j in selected],'actual_phase_equations':[list(m4[i])for i in eq],'maximum_r_degree':max(q.degree()for pair in pairs for q in pair),'maximum_coefficient_bits':max(max(int(q.numer().height_bits()),int(q.denom()).bit_length())for pair in pairs for q in pair),'seconds':time.monotonic()-st};assert meta['maximum_r_degree']<=100 and meta['maximum_coefficient_bits']<=40000;tag=f'eps{epsilon}_{variant}';(ROOT/f'work/after_threeL_closed_H_{tag}_matrix.json').write_text(json.dumps(meta,indent=2)+'\n');signal.alarm(0);assert time.monotonic()-st<600;print('CLOSED_H_RATIONAL_PROFILE_MATRIX',epsilon,variant,'N',N,'rank',rank,'degree',meta['maximum_r_degree'],'seconds',time.monotonic()-st,flush=True);return{'N':N,'pairs':pairs,'matrixids':matrixids,'targetids':targetids,'variables':[[j,0,0]for j in range(N)],'pinned_inputs':pins,'field_metadata':meta,'all_field_columns':columns,'all_field_targets':targets,'all_source_labels':labels,'phase_monomials':m4}

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--epsilon',type=int,default=1);ap.add_argument('--variant',default='forward');a=ap.parse_args();build(a.epsilon,a.variant)
