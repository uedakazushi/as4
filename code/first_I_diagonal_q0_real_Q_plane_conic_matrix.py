"""Actual closedq0 real-component three-phase conic-recognition source, bothfieldcoefficients.

Afterprovedtopplanea=b0:Q*degree3+Pf*degree1,21phase5equations,
195sources. Removeonlyactualr-baseunitdivisors/nonzeronumberfieldconstants.
Native100source-degree/40000bit/1mproducts,120s/600s/2GiB/2mcells.
"""
import argparse,hashlib,itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,nmod_mat
from first_I_diagonal_q0_closed_real_Q_recognition_matrix import build as fullbuild
from first_I_diagonal_quadratic_parent_closed_field_unit_gcd import Field
from first_I_reflected_regular_points import ROOT,archive

def build(epsilon=0,variant='forward'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));d=fullbuild(0,'forward');F=Field(6);Z=fmpq_poly([]);O=fmpq_poly([1]);zz=(Z,Z);m4=d['phase_monomials'];m2five=[tuple(v.count(i)for i in range(5))for v in itertools.combinations_with_replacement(range(5),2)];m2=[tuple(v.count(i)for i in range(3))for v in itertools.combinations_with_replacement(range(3),2)];m3=[tuple(v.count(i)for i in range(3))for v in itertools.combinations_with_replacement(range(3),3)];m1=[tuple(int(i==j)for i in range(3))for j in range(3)];m5=[tuple(v.count(i)for i in range(3))for v in itertools.combinations_with_replacement(range(3),5)];idx={m:j for j,m in enumerate(m5)};units=[(fmpq_poly([0,1]),Z),(fmpq_poly([-1]),fmpq_poly([0,0,1])),(fmpq_poly([3]),fmpq_poly([0,0,1]))]
 def add(a,b):return(a[0]+b[0],a[1]+b[1])
 def normalize(row):
  row={m:v for m,v in row.items()if any(v)};record=[]
  if not row:return row,record
  for unit_index,U in enumerate(units):
   for _ in range(100):
    nonzero=list(row.values());G=F.gcd(nonzero[0],U)
    for pair in nonzero[1:]:
     if max(q.degree()for q in G)==0:break
     G=F.gcd(G,pair)
    if max(q.degree()for q in G)==0:break
    new={}
    for m,pair in row.items():q,rem=F.divmod(pair,G);assert not any(rem)and F.mul(q,G)==pair;new[m]=q
    uq,ur=F.divmod(U,G);assert not any(ur)and F.mul(uq,G)==U;row=new;record.append({'unit_index':unit_index,'divisor':[list(map(str,q.coeffs()))for q in G]})
   else:raise AssertionError('unitcontent100divisioncap')
  pivot=next(iter(row.values()));degree=max(q.degree()for q in pivot);a,b=pivot[0][degree],pivot[1][degree];norm=a*a-6*a*b+b*b;assert norm;iv=((a-6*b)/norm,-b/norm);scalar=(fmpq_poly([iv[0]]),fmpq_poly([iv[1]]));row={m:F.mul(pair,scalar)for m,pair in row.items()};record.append({'numberfield_scalar_unit_inverse':list(map(str,iv))});return row,record
 Q=[];records=[]
 for i in range(30):
  row={}
  for at,pair in d['all_field_columns'][15*i].items():
   mon=tuple(a-b for a,b in zip(m4[at],m2five[0]));assert min(mon)>=0
   if not any(mon[3:]):row[mon[:3]]=pair
  row,rec=normalize(row);Q.append(row);records.append(['Q',i,rec])
 Pf=[]
 for i in range(15):
  row={m4[at][:3]:pair for at,pair in d['all_field_columns'][450+i].items()if not any(m4[at][3:])};row,rec=normalize(row);Pf.append(row);records.append(['Pf',i,rec])
 P={}
 for at,pair in d['all_field_targets'][0].items():
  mon=tuple(a-int(j==3)for j,a in enumerate(m4[at]));assert min(mon)>=0
  if not any(mon[3:]):P[mon[:3]]=pair
 P,rec=normalize(P);records.append(['P',0,rec]);targetraw=archive('research_inputs/first_I_diagonal_constructed_plane_two_conic_targets_original_coordinates.json.gz')['record'];powers=[(1,0),(0,1)]
 for j in range(2,101):a,b=powers[-1];powers.append((-b,a-6*b))
 def red(co):
  assert not co['imag']and co['den']==[[[0,0],'1']];dd=[{},{}]
  for(a,b),v in co['real']:
   for part in range(2):dd[part][a]=dd[part].get(a,fmpq(0))+fmpq(v)*powers[b][part]
  return tuple(fmpq_poly([dd[p].get(j,0)for j in range(max(dd[p],default=-1)+1)])for p in range(2))
 Y=(fmpq_poly([fmpq(epsilon,10)]),fmpq_poly([fmpq(epsilon,10)]));conics=[]
 for k,raw in enumerate(targetraw['actual_conic_targets_both_y_components']):
  row={}
  for(i,j),pair in zip(targetraw['actual_three_phase_quadratic_monomial_pairs'],raw):mon=tuple(int(i==a)+int(j==a)for a in range(3));row[mon]=red(pair[epsilon])
  row,rec=normalize(row);conics.append(row);records.append(['target_conic',k,rec])
 targets=[]
 for conic in conics:
  row={}
  for mon,v in P.items():
   for mm,w in conic.items():m=tuple(a+b for a,b in zip(mon,mm));row[idx[m]]=add(row.get(idx[m],zz),F.mul(v,w))
  targets.append(row)
 columns=[];labels=[]
 for i,row in enumerate(Q):
  for mon in m3:columns.append({idx[tuple(a+b for a,b in zip(m,mon))]:v for m,v in row.items()});labels.append(['Q',i,list(mon)])
 for i,row in enumerate(Pf):
  for mon in m1:columns.append({idx[tuple(a+b for a,b in zip(m,mon))]:v for m,v in row.items()});labels.append(['Pf',i,list(mon)])
 assert len(columns)==345 and len(columns)*21<=2000000;p=1009;roots=[v for v in range(p)if(v*v+6*v+1)%p==0];sv=roots[0]
 def evc(c):return int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)%p
 def ev(v,rv=2,sv=sv):return(evc(v[0](rv))+sv*evc(v[1](rv)))%p
 numeric=[[ev(col.get(i,zz))for i in range(21)]for col in columns];priority=list(range(345))if variant=='forward'else list(reversed(range(345)));RR,rank=nmod_mat([numeric[j]for j in priority],p).transpose().rref();chosen=[priority[next(j for j in range(345)if RR[i,j])]for i in range(rank)];R,rk=nmod_mat([numeric[j]for j in chosen],p).rref();eq=[next(j for j in range(21)if R[i,j])for i in range(rk)];assert rank==rk;aug=[nmod_mat([numeric[j]for j in chosen]+[[ev(tar.get(i,zz))for i in range(21)]],p).rank()for tar in targets];print('FINITE_Q0_REAL_Q_PLANE_CONIC_MEMBERSHIP',epsilon,variant,'rank',rank,'aug',aug,flush=True);assert aug==[rank,rank],('Pconic_membership_fails',rank,aug)
 support=set()
 for rv,ss in itertools.product([2,3,4],roots):
  A=nmod_mat([[ev(columns[j].get(i,zz),rv,ss)for j in chosen]for i in eq],p);T=nmod_mat([[ev(tar.get(i,zz),rv,ss)for tar in targets]for i in eq],p)
  try:X=A.solve(T)
  except ZeroDivisionError:continue
  support.update(j for j in range(rank)if any(X[j,h]for h in range(2)))
 selected=[chosen[j]for j in sorted(support)];R,N=nmod_mat([numeric[j]for j in selected],p).rref();eq=[next(j for j in range(21)if R[i,j])for i in range(N)];assert N==len(selected);pairs=[];lookup={}
 def pid(pair):
  key=tuple(map(str,pair))
  if key not in lookup:lookup[key]=len(pairs);pairs.append(pair)
  return lookup[key]
 matrixids=[[pid(columns[j].get(i,zz))for j in selected]for i in eq];targetids=[[pid(tar.get(i,zz))for tar in targets]for i in eq];pins=dict(d['pinned_inputs']);tp='research_inputs/first_I_diagonal_constructed_plane_two_conic_targets_original_coordinates.json.gz';pins[tp]=hashlib.sha256((ROOT/tp).read_bytes()).hexdigest();meta={'status':'EXACT_Q0_REAL_Q_PLANE_CONIC_COEFFICIENT_MATRIX_FINITE_SELECTOR_NOT_PROOF','epsilon':epsilon,'epsilon_role':'REAL_y_COMPONENT_INDEX_NOT_COVER_SIGN','variant':variant,'N':N,'rank':rank,'actual_source_column_indices':selected,'actual_source_labels':[labels[j]for j in selected],'source_phase_equations':[list(m5[i])for i in eq],'maximum_r_degree':max(q.degree()for pair in pairs for q in pair),'normalization_unit_ledger':records,'native_field_products':F.products,'native_max_degree':F.max_degree,'native_max_bits':F.max_bits,'seconds':time.monotonic()-st};assert meta['maximum_r_degree']<=100;signal.alarm(0);assert time.monotonic()-st<600;(ROOT/f'work/q0_plane_conic_component{epsilon}_{variant}_matrix.json').write_text(json.dumps(meta,indent=2)+'\n');print('PASS_Q0_REAL_Q_PLANE_CONIC_MATRIX',epsilon,variant,'N',N,'rdegree',meta['maximum_r_degree'],'products',F.products,'bits',F.max_bits,'seconds',time.monotonic()-st,flush=True);return{'N':N,'pairs':pairs,'matrixids':matrixids,'targetids':targetids,'variables':[[j,0,0]for j in range(N)],'pinned_inputs':pins,'field_metadata':meta,'all_field_columns':columns,'all_field_targets':targets,'all_source_labels':labels,'phase_monomials':m5,'plane_Q':Q,'plane_Pf':Pf,'plane_P':P,'plane_conics':conics}
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--epsilon',type=int,default=0);ap.add_argument('--variant',default='forward');a=ap.parse_args();build(a.epsilon,a.variant)
