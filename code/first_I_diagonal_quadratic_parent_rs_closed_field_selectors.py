"""Finite guide at two candidate scalar closed fields; not a charzero proof."""
import gc,gzip,hashlib,itertools,json,resource,signal,time
from flint import fmpq,nmod_mat
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));p=1009;rv=2;src=archive('certificates/first_I_diagonal_general_quadratic_parent_J_quotient_global_polynomial_seven_and_full495_source.json.gz')['fresh_full495Pf_via_actual_unit_kernel'];fields=[('t2_two',[1,6,1]),('t2_25over6',[1,-98,1])];points=[]
 for label,co in fields:
  roots=[s for s in range(p)if sum(c*pow(s,k,p)for k,c in enumerate(co))%p==0];assert len(roots)==2;sv=roots[0];assert rv*sv*(sv-1)*(sv+1)*(rv*rv*sv-1)*(rv*rv*sv+1)*(rv*rv*sv+3)%p;points.append({'label':label,'minimal_polynomial':co,'roots':roots,'s':sv})
 m4=[tuple(w.count(i)for i in range(7))for w in itertools.combinations_with_replacement(range(7),4)];m5=[tuple(w.count(i)for i in range(7))for w in itertools.combinations_with_replacement(range(7),5)];index5={m:j for j,m in enumerate(m5)};shift=[[index5[tuple(a+int(k==j)for j,a in enumerate(m))]for m in m4]for k in range(7)];A=[[]for point in points];inverse={};powers_r=[pow(rv,k,p)for k in range(32)];powers_s=[[pow(point['s'],k,p)for k in range(64)]for point in points]
 def evall(row):
  out=[{tuple(m):0 for m,co in row}for point in points]
  for m,co in row:
   key=tuple(m)
   for a,b,v in co:
    c=fmpq(v);d=int(c.denominator)
    if d not in inverse:inverse[d]=pow(d%p,-1,p)
    val=int(c.numerator)%p*inverse[d]%p*powers_r[a]%p
    for h in range(len(points)):out[h][key]=(out[h][key]+val*powers_s[h][b])%p
  return[[one.get(m,0)for m in m4]for one in out]
 for count,rec in enumerate(src['row_files']):
  raw=(ROOT/rec['path']).read_bytes();assert hashlib.sha256(raw).hexdigest()==rec['sha256'];row=json.loads(gzip.decompress(raw))['actual_unit_normalized_phase_coefficients'];values=evall(row)
  for h,value in enumerate(values):A[h].append(value)
  if count%64==63:print('FINITE_CLOSED_RS_SOURCE',count+1,'seconds',time.monotonic()-st,flush=True)
 target=[evall(src['actual_unit_normalized_original_P_L_targets'][i])for i in [0,2]];results=[]
 for h,point in enumerate(points):
  signal.alarm(120);rank=nmod_mat(A[h],p).rank();quartic=[nmod_mat(A[h]+[tar[h]],p).rank()for tar in target];rows=[];labels=[]
  for i,row in enumerate(A[h]):
   for k in range(7):
    value=[0]*len(m5)
    for j,c in enumerate(row):value[shift[k][j]]=c
    rows.append(value);labels.append([i,k])
  assert len(rows)*len(m5)<=2000000;R,rk=nmod_mat(rows,p).transpose().rref();selected=[next(j for j in range(len(rows))if R[i,j])for i in range(rk)];basis=[rows[j]for j in selected];quintic=[]
  for tar in target:
   value=[0]*len(m5)
   for j,c in enumerate(tar[h]):value[shift[6][j]]=c
   quintic.append(nmod_mat(basis+[value],p).rank())
  R4,rk4=nmod_mat(A[h],p).transpose().rref();chosen4=[next(j for j in range(len(A[h]))if R4[i,j])for i in range(rk4)];B4=nmod_mat([A[h][j]for j in chosen4],p);R4b,rk4b=B4.rref();eq4=[next(j for j in range(len(m4))if R4b[i,j])for i in range(rk4b)];assert rk4==rk4b
  R5b,rk5b=nmod_mat(basis,p).rref();eq5=[next(j for j in range(len(m5))if R5b[i,j])for i in range(rk5b)];assert rk5b==rk
  if point['label']=='t2_two':variables=[labels[j]for j in selected];equations=[m5[j]for j in eq5];target_multiplier=6;degree=5
  else:variables=[[j,-1]for j in chosen4];equations=[m4[j]for j in eq4];target_multiplier=-1;degree=4
  selector={'status':'FINITE_ONLY_CLOSED_FIELD_SELECTED_SQUARE_CANDIDATE','case':point['label'],'minimal_polynomial':point['minimal_polynomial'],'p':p,'r_point':rv,'s_point':point['s'],'source_field_dimension':len(variables),'QQ_regular_representation_dimension':2*len(variables),'actual_original_Pf_index_phase_multiplier_variables':variables,'actual_phase_equations':list(map(list,equations)),'target_multiplier_phase_index':target_multiplier,'phase_degree':degree}
  (ROOT/f"work/quadratic_parent_rs_closed_{point['label']}_selector.json").write_text(json.dumps(selector,indent=2)+'\n')
  result={**point,'r':rv,'quartic_source_rank':rank,'quartic_E_M_augmented_ranks':quartic,'quintic_Pf_times_phase_rank':rk,'beta_PL_E_M_augmented_ranks':quintic,'selected_actual_Pf_index_phase_multiplier':[labels[j]for j in selected]};results.append(result);print('FINITE_CLOSED_RS_BETA_PL',point['label'],'quartic',rank,quartic,'quintic',rk,quintic,'seconds',time.monotonic()-st,flush=True);del R,rows,basis;gc.collect();assert time.monotonic()-st<600
 out={'status':'FINITE_ONLY_CLOSED_S_FIELDS_ORIGINAL_PF_AND_BETA_PL_GUIDE','p':p,'results':results,'seconds':time.monotonic()-st};(ROOT/'work/quadratic_parent_rs_closed_field_selectors.json').write_text(json.dumps(out,indent=2)+'\n');signal.alarm(0);return out

if __name__=='__main__':run()
