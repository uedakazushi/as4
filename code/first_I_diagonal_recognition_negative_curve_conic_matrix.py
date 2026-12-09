"""Actual polefreeconic REAL/y components overbothpolarcurves QQ[s].
Onlyknownworkingunits removed;positivePconic identities needed.
100sourceDegree/40000bit/1mproducts/2mcells/120s/600s/2GiB.
"""
import argparse,hashlib,itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,nmod_mat
from first_I_diagonal_recognition_negative_curve_beta_matrix import build as fullbuild
from first_I_reflected_regular_points import ROOT,archive

def build(point='rm1_conic_component0',variant='forward'):
 st=time.monotonic();signal.alarm(120);physical,part=point.split('_conic_component');part=int(part);assert physical in['rm1','rsm1']and part in[0,1];d=fullbuild(physical,'reverse');z=fmpq_poly([]);s=fmpq_poly([0,1]);units=[s,s-1,s+1,s+3 if physical=='rm1'else 3*s+1];products=0;maxdeg=0;maxbits=0;ledger=[]
 def bound(p):
  nonlocal maxdeg,maxbits
  maxdeg=max(maxdeg,int(p.degree()));maxbits=max(maxbits,int(p.numer().height_bits()),int(p.denom()).bit_length());assert maxdeg<=100 and maxbits<=40000 and len(p)<=100000;return p
 def mul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 def normalize(row,label):
  row={m:p for m,p in row.items()if p};rec=[]
  if not row:ledger.append([label,rec]);return row
  for k,U in enumerate(units):
   for _ in range(100):
    G=U
    for p in row.values():
     G=G.gcd(p)
     if G.degree()==0:break
    if G.degree()==0:break
    new={}
    for m,p in row.items():q,rem=divmod(p,G);assert not rem and mul(q,G)==p;new[m]=bound(q)
    q,rem=divmod(U,G);assert not rem and mul(q,G)==U;row=new;rec.append([k,list(map(str,G.coeffs()))])
   else:raise AssertionError('100unitdivisioncap')
  pivot=next(iter(row.values()));lc=pivot[pivot.degree()];row={m:bound(p/lc)for m,p in row.items()};rec.append(['nonzero_QQ_scale',str(lc)]);ledger.append([label,rec]);return row
 Q=[normalize({m[:3]:p for m,p in row.items()if not any(m[3:])},['Q',i])for i,row in enumerate(d['primitive_Q'])];Pf=[normalize({m[:3]:p for m,p in row.items()if not any(m[3:])},['Pf',i])for i,row in enumerate(d['primitive_Pf'])];P=normalize({m[:3]:p for m,p in d['primitive_P'].items()if not any(m[3:])},['P']);path='research_inputs/first_I_diagonal_constructed_plane_two_conic_targets_original_coordinates.json.gz';targetsraw=archive(path)['record'];m2=[tuple(v.count(i)for i in range(3))for v in itertools.combinations_with_replacement(range(3),2)];m3=[tuple(v.count(i)for i in range(3))for v in itertools.combinations_with_replacement(range(3),3)];m1=[tuple(int(i==j)for i in range(3))for j in range(3)];m5=[tuple(v.count(i)for i in range(3))for v in itertools.combinations_with_replacement(range(3),5)];idx={m:i for i,m in enumerate(m5)};conics=[]
 for k,raw in enumerate(targetsraw['actual_conic_targets_both_y_components']):
  parsed=[]
  for(i,j),pair in zip(targetsraw['actual_three_phase_quadratic_monomial_pairs'],raw):
   co=pair[part];assert not co['imag']and co['den']==[[[0,0],'1']];mon=tuple(int(i==v)+int(j==v)for v in range(3));parsed.append((mon,co['real']))
  shift=max((a for mon,co in parsed for(a,b),c in co),default=0)if physical=='rsm1'else 0;row={}
  for mon,co in parsed:
   dd={}
   for(a,b),c in co:c=fmpq(c)*(-1)**a;j=b-a+shift if physical=='rsm1'else b;assert j>=0;dd[j]=dd.get(j,fmpq(0))+fmpq(c)
   row[mon]=bound(fmpq_poly([dd.get(j,0)for j in range(max(dd,default=-1)+1)]))
  conics.append(normalize(row,['actual_conic',k,'component',part,'s_clear_power',shift]))
 targets=[]
 for conic in conics:
  row={}
  for m,p in P.items():
   for mon,c in conic.items():j=idx[tuple(a+b for a,b in zip(m,mon))];row[j]=bound(row.get(j,z)+mul(p,c))
  targets.append(row)
 columns=[];labels=[]
 for i,row in enumerate(Q):
  for mon in m3:columns.append({idx[tuple(a+b for a,b in zip(m,mon))]:p for m,p in row.items()});labels.append(['Qreal',i,list(mon)])
 for i,row in enumerate(Pf):
  for mon in m1:columns.append({idx[tuple(a+b for a,b in zip(m,mon))]:p for m,p in row.items()});labels.append(['Pf',i,list(mon)])
 assert len(columns)==345;p=1009;sv=4
 def ev(q):v=q(sv);return int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)%p
 numeric=[[ev(col.get(i,z))for i in range(21)]for col in columns];priority=list(range(345))if variant=='forward'else list(reversed(range(345)));RR,rank=nmod_mat([numeric[j]for j in priority],p).transpose().rref();chosen=[priority[next(j for j in range(345)if RR[i,j])]for i in range(rank)];R,rk=nmod_mat([numeric[j]for j in chosen],p).rref();eq=[next(j for j in range(21)if R[i,j])for i in range(rk)];aug=[nmod_mat([numeric[j]for j in chosen]+[[ev(tar.get(i,z))for i in range(21)]],p).rank()for tar in targets];print('FINITE_POLAR_CURVE_CONIC_MEMBERSHIP',point,variant,rank,aug,flush=True);assert rk==rank and aug==[rank,rank];support=set()
 for val in[2,4,5,6]:
  def evat(q):v=q(val);return int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)%p
  A=nmod_mat([[evat(columns[j].get(i,z))for j in chosen]for i in eq],p);T=nmod_mat([[evat(tar.get(i,z))for tar in targets]for i in eq],p)
  try:X=A.solve(T)
  except ZeroDivisionError:continue
  support.update(j for j in range(rank)if any(X[j,h]for h in range(2)))
 selected=[chosen[j]for j in sorted(support)];R,N=nmod_mat([numeric[j]for j in selected],p).rref();eq=[next(j for j in range(21)if R[i,j])for i in range(N)];assert N==len(selected);polys=[];lookup={}
 def pid(q):
  key=str(q)
  if key not in lookup:lookup[key]=len(polys);polys.append(q)
  return lookup[key]
 matrixids=[[pid(columns[j].get(i,z))for j in selected]for i in eq];targetids=[[pid(tar.get(i,z))for tar in targets]for i in eq];pins=dict(d['pinned_inputs']);pins[path]=hashlib.sha256((ROOT/path).read_bytes()).hexdigest();meta={'status':'EXACT_POLAR_CURVE_CONIC_SOURCE_FINITE_SELECTOR_NOT_PROOF','point':point,'physical_curve':physical,'actual_real_y_component':part,'variant':variant,'N':N,'rank':rank,'actual_source_column_indices':selected,'actual_source_labels':[labels[j]for j in selected],'actual_phase_equations':[list(m5[i])for i in eq],'actual_only_workingunit_division_ledger':ledger,'actual_beta_unit_bridge':'ConicproofusesthePRIORallclosedplanelemma,betausedthere. HereP*eachactualREAL/yconiccomponentispositiveinoriginalnecessaryQ/Pf.','native_products':products,'native_max_degree':maxdeg,'native_max_bits':maxbits,'matrix_source_s_degree':max(q.degree()for q in polys),'seconds':time.monotonic()-st};(ROOT/f'work/recognition_polar_curve_{point}_{variant}_matrix.json').write_text(json.dumps(meta,indent=2)+'\n');signal.alarm(0);print('PASS_POLAR_CURVE_CONIC_MATRIX',point,variant,'N',N,'degree',meta['matrix_source_s_degree'],'seconds',time.monotonic()-st,flush=True);return {'N':N,'polys':polys,'matrixids':matrixids,'targetids':targetids,'variables':[[j,0,0]for j in range(N)],'pinned_inputs':pins,'field_metadata':meta,'all_columns':columns,'all_targets':targets,'phase_monomials':m5}
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--point',default='rm1_conic_component0');ap.add_argument('--variant',default='forward');a=ap.parse_args();build(a.point,a.variant)
