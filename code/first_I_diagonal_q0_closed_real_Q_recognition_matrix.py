"""Actual real Q30/Pf15 at t^2=2, K=QQ[s]/(s^2+6s+1)[r].
OriginalAS necessity follows proven global positive J closure (165).
Only actual baseunit divisors/nonzero numberfield constants removed.
100degree/40000bit/1mproducts;2mcells/120sstage/600s/2GiB.
"""
import argparse,hashlib,itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,nmod_mat
from first_I_diagonal_quadratic_parent_closed_field_unit_gcd import Field
from first_I_reflected_regular_points import ROOT,archive

def build(epsilon=0,variant='forward'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));path='research_inputs/first_I_diagonal_after_threeL_original_Q_cover_and_adapted_Pf15_integer_source.json.gz';src=archive(path)['records'];rawQ=src['verified_cover_unit_primitive'];rawPf=src['verified_Pf15_P'];c1=6;F=Field(c1);z=fmpq_poly([]);one=fmpq_poly([1]);zz=(z,z);powers=[(1,0),(0,1)]
 for _ in range(2,101):a,b=powers[-1];powers.append((-b,a-c1*b))
 def red(row,triple=False):
  dd=[{},{}]
  for item in row:
   a,b,c=item if triple else(item[0][0],item[0][1],item[1]);assert 0<=a<=100 and 0<=b<=100
   for part in range(2):dd[part][a]=dd[part].get(a,fmpq(0))+fmpq(c)*powers[b][part]
  return tuple(fmpq_poly([dd[k].get(j,0)for j in range(max(dd[k],default=-1)+1)])for k in range(2))
 units=[(fmpq_poly([0,1]),z),(fmpq_poly([-1]),fmpq_poly([0,0,1])),(fmpq_poly([3]),fmpq_poly([0,0,1]))];ledger=[]
 def normalize(row,label):
  row={m:v for m,v in row.items()if any(v)};rec=[]
  if not row:ledger.append([label,rec]);return row
  for k,U in enumerate(units):
   for repeat in range(100):
    G=U
    for pair in row.values():
     G=F.gcd(G,pair)
     if max(q.degree()for q in G)==0:break
    if max(q.degree()for q in G)==0:break
    new={}
    for m,pair in row.items():q,rem=F.divmod(pair,G);assert not any(rem)and F.mul(q,G)==pair;new[m]=q
    q,rem=F.divmod(U,G);assert not any(rem)and F.mul(q,G)==U;row=new;rec.append([k,[list(map(str,q.coeffs()))for q in G]])
   else:raise AssertionError('100unitdivisioncap')
  pivot=next(iter(row.values()));d=max(q.degree()for q in pivot);a,b=pivot[0][d],pivot[1][d];norm=a*a-c1*a*b+b*b;assert norm;iv=((a-c1*b)/norm,-b/norm);row={m:F.mul(v,(fmpq_poly([iv[0]]),fmpq_poly([iv[1]])))for m,v in row.items()};rec.append(['constant_unit_inverse',list(map(str,iv))]);ledger.append([label,rec]);return row
 m2=[tuple(v.count(i)for i in range(5))for v in itertools.combinations_with_replacement(range(5),2)];m4=[tuple(v.count(i)for i in range(5))for v in itertools.combinations_with_replacement(range(5),4)];idx={m:i for i,m in enumerate(m4)};columns=[];labels=[];quadrics=[]
 for i,raw in enumerate(rawQ['actual_original15Q_polynomial_both_y_components']):
  for part in range(2):
   row=normalize({m:red(pair[part])for m,pair in zip(m2,raw)},['Qreal',i,part]);quadrics.append(row)
   for mon in m2:columns.append({idx[tuple(a+b for a,b in zip(m,mon))]:v for m,v in row.items()});labels.append(['Qreal',i,part,list(mon)])
 pf=[]
 for i,raw in enumerate(rawPf['actual_unit_normalized_Pf_rows']):row=normalize({tuple(m):red(co,True)for m,co in raw},['Pf',i]);pf.append(row);columns.append({idx[m]:v for m,v in row.items()});labels.append(['Pf',i])
 P=normalize({tuple(m):red(co,True)for m,co in rawPf['actual_unit_normalized_mainP']},['P']);targets=[{idx[tuple(a+int(j==k)for j,a in enumerate(m))]:v for m,v in P.items()}for k in [3,4]];p=1009;roots=[v for v in range(p)if(v*v+c1*v+1)%p==0];assert len(roots)==2
 def evc(c):return int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)%p
 def ev(pair,rv=2,sv=roots[0]):return(evc(pair[0](rv))+sv*evc(pair[1](rv)))%p
 numeric=[[ev(col.get(i,zz))for i in range(70)]for col in columns];priority=list(range(465))if variant=='forward'else list(reversed(range(465)));RR,rank=nmod_mat([numeric[j]for j in priority],p).transpose().rref();chosen=[priority[next(j for j in range(465)if RR[i,j])]for i in range(rank)];R,rk=nmod_mat([numeric[j]for j in chosen],p).rref();eq=[next(j for j in range(70)if R[i,j])for i in range(rk)];assert rk==rank;aug=[nmod_mat([numeric[j]for j in chosen]+[[ev(tar.get(i,zz))for i in range(70)]],p).rank()for tar in targets];assert aug==[rank,rank],('q0_phase4_membership',rank,aug);support=set()
 for rv,sv in itertools.product([2,3,4],roots):
  A=nmod_mat([[ev(columns[j].get(i,zz),rv,sv)for j in chosen]for i in eq],p);T=nmod_mat([[ev(tar.get(i,zz),rv,sv)for tar in targets]for i in eq],p)
  try:X=A.solve(T)
  except ZeroDivisionError:continue
  support.update(j for j in range(rank)if any(X[j,h]for h in range(2)))
 selected=[chosen[j]for j in sorted(support)];R,N=nmod_mat([numeric[j]for j in selected],p).rref();eq=[next(j for j in range(70)if R[i,j])for i in range(N)];assert N==len(selected)and N*N<=2000000;pairs=[];lookup={}
 def pid(pair):
  key=tuple(map(str,pair))
  if key not in lookup:lookup[key]=len(pairs);pairs.append(pair)
  return lookup[key]
 matrixids=[[pid(columns[j].get(i,zz))for j in selected]for i in eq];targetids=[[pid(tar.get(i,zz))for tar in targets]for i in eq];inputs=[path,'certificates/first_I_diagonal_adapted_five_original_Q15_J_closed_real_components_necessary_all_closed.json.gz','certificates/first_I_diagonal_after_threeL_constant_determinant48_constructed_recognition_coordinates.json.gz'];pins={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in inputs};meta={'status':'Q0_ORIGINAL_REAL_Q_PF_EXACT_MATRIX_FINITE_SELECTOR_NOT_PROOF','epsilon':0,'variant':variant,'minimal_polynomial':[1,c1,1],'N':N,'full_source_rank':rank,'actual_source_column_indices':selected,'actual_source_labels':[labels[j]for j in selected],'actual_phase_equations':[list(m4[i])for i in eq],'maximum_r_degree':max(q.degree()for pair in pairs for q in pair),'normalization_unit_ledger':ledger,'native_field_products':F.products,'native_max_degree':F.max_degree,'native_max_bits':F.max_bits,'seconds':time.monotonic()-st};(ROOT/f'work/q0_closed_real_Q_{variant}_matrix.json').write_text(json.dumps(meta,indent=2)+'\n');signal.alarm(0);assert time.monotonic()-st<600;print('PASS_Q0_ORIGINAL_REAL_Q_MATRIX',variant,'N',N,'degree',meta['maximum_r_degree'],'products',F.products,'seconds',time.monotonic()-st,flush=True);return {'N':N,'pairs':pairs,'matrixids':matrixids,'targetids':targetids,'variables':[[j,0,0]for j in range(N)],'pinned_inputs':pins,'field_metadata':meta,'all_field_columns':columns,'all_field_targets':targets,'all_source_labels':labels,'phase_monomials':m4,'plane_Q':quadrics,'plane_Pf':pf,'plane_P':P}
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--variant',default='forward');a=ap.parse_args();build(variant=a.variant)
