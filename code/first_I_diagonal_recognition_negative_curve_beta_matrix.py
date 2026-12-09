"""Actual beta*P*ell/m curve source, r=-1 orrs=-1, overQQ[s].
ALL30realQ necessary165;actualbeta fromHinvrow4,notlastphase.
Only known workingunit polynomial divisors removed. Source100degree/
40000bit/100kterms/1mproducts;2mcells/120s/600s/2GiB.
"""
import argparse,hashlib,itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive

def build(point='rm1',variant='forward'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));source='research_inputs/first_I_diagonal_after_threeL_original_Q_cover_and_adapted_Pf15_integer_source.json.gz';fixed=archive(source)['records'];Q=fixed['verified_cover_unit_primitive'];F=fixed['verified_Pf15_P'];prior='certificates/first_I_diagonal_after_threeL_constant_determinant48_constructed_recognition_coordinates.json.gz';adapt=archive(prior)['fresh_actual_constant_determinant48_adapted_coordinates'];z=fmpq_poly([]);o=fmpq_poly([1]);s=fmpq_poly([0,1]);units=[s,s-1,s+1,s+3 if point=='rm1'else 3*s+1];products=0;maxdegree=0;maxbits=0;ledger=[]
 def bound(p):
  nonlocal maxdegree,maxbits
  maxdegree=max(maxdegree,int(p.degree()));maxbits=max(maxbits,int(p.numer().height_bits()),int(p.denom()).bit_length());assert maxdegree<=100 and maxbits<=40000 and len(p)<=100000;return p
 def mul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 def redrow(raw,triple=False):
  parsed={}
  for m,co in raw:
   parsed[tuple(m)]=[(a,b,fmpq(c))for a,b,c in co]if triple else[(ab[0],ab[1],fmpq(c))for ab,c in co]
  shift=max((a for co in parsed.values()for a,b,c in co),default=0)if point=='rsm1'else 0;result={}
  for m,co in parsed.items():
   dd={}
   for a,b,c in co:c*=(-1)**a;k=b-a+shift if point=='rsm1'else b;assert k>=0;dd[k]=dd.get(k,fmpq(0))+c
   result[m]=bound(fmpq_poly([dd.get(k,0)for k in range(max(dd,default=-1)+1)]))
  return result,shift
 def normalize(row,label,shift):
  row={m:p for m,p in row.items()if p};rec=[]
  if not row:ledger.append([label,shift,rec]);return row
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
   else:raise AssertionError('100unitdivisions')
  pivot=next(iter(row.values()));lc=pivot[pivot.degree()];assert lc;row={m:bound(p/lc)for m,p in row.items()};rec.append(['nonzero_QQ_scale',str(lc)]);ledger.append([label,shift,rec]);return row
 m2=[tuple(v.count(i)for i in range(5))for v in itertools.combinations_with_replacement(range(5),2)];m3=[tuple(v.count(i)for i in range(5))for v in itertools.combinations_with_replacement(range(5),3)];m1=[tuple(int(i==j)for i in range(5))for j in range(5)];m5=[tuple(v.count(i)for i in range(5))for v in itertools.combinations_with_replacement(range(5),5)];idx={m:i for i,m in enumerate(m5)};quads=[]
 for i,raw in enumerate(Q['actual_original15Q_polynomial_both_y_components']):
  for part in range(2):row,sh=redrow([[m,pair[part]]for m,pair in zip(m2,raw)]);quads.append(normalize(row,['Qreal',i,part],sh))
 pf=[]
 for i,raw in enumerate(F['actual_unit_normalized_Pf_rows']):row,sh=redrow(raw,True);pf.append(normalize(row,['Pf',i],sh))
 P,sh=redrow(F['actual_unit_normalized_mainP'],True);P=normalize(P,['P'],sh);beta_raw=[]
 for m,co in zip(m1,adapt['actual_polynomial_inverse'][4]):assert not co['imag']and co['den']==[[[0,0],'1']];beta_raw.append([m,co['real']])
 beta,sh=redrow(beta_raw);beta=normalize(beta,['actual_beta_Hinv_row4'],sh);targets=[]
 for k in[3,4]:
  row={}
  for m,p in P.items():
   for mon,b in beta.items():mm=tuple(a+c+int(j==k)for j,(a,c)in enumerate(zip(m,mon)));row[idx[mm]]=bound(row.get(idx[mm],z)+mul(p,b))
  targets.append(row)
 columns=[];labels=[]
 for i,row in enumerate(quads):
  for mon in m3:columns.append({idx[tuple(a+b for a,b in zip(m,mon))]:p for m,p in row.items()});labels.append(['Qreal',i,list(mon)])
 for i,row in enumerate(pf):
  for mon in m1:columns.append({idx[tuple(a+b for a,b in zip(m,mon))]:p for m,p in row.items()});labels.append(['Pf',i,list(mon)])
 assert len(columns)==1125 and 1125*126<=2000000;p=1009;sv=4
 def ev(q):v=q(sv);return int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)%p
 numeric=[[ev(col.get(i,z))for i in range(126)]for col in columns];priority=list(range(1125))if variant=='forward'else list(reversed(range(1125)));RR,rank=nmod_mat([numeric[j]for j in priority],p).transpose().rref();chosen=[priority[next(j for j in range(1125)if RR[i,j])]for i in range(rank)];R,rk=nmod_mat([numeric[j]for j in chosen],p).rref();eq=[next(j for j in range(126)if R[i,j])for i in range(rk)];assert rank==rk;aug=[nmod_mat([numeric[j]for j in chosen]+[[ev(tar.get(i,z))for i in range(126)]],p).rank()for tar in targets];print('FINITE_POLAR_CURVE_BETA_MEMBERSHIP',point,variant,rank,aug,flush=True);assert aug==[rank,rank];support=set()
 for val in[2,4,5,6]:
  def evat(q):v=q(val);return int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)%p
  A=nmod_mat([[evat(columns[j].get(i,z))for j in chosen]for i in eq],p);T=nmod_mat([[evat(tar.get(i,z))for tar in targets]for i in eq],p)
  try:X=A.solve(T)
  except ZeroDivisionError:continue
  support.update(j for j in range(rank)if any(X[j,h]for h in range(2)))
 selected=[chosen[j]for j in sorted(support)];R,N=nmod_mat([numeric[j]for j in selected],p).rref();eq=[next(j for j in range(126)if R[i,j])for i in range(N)];assert N==len(selected)and N*N<=2000000;polys=[];lookup={}
 def pid(q):
  key=str(q)
  if key not in lookup:lookup[key]=len(polys);polys.append(q)
  return lookup[key]
 matrixids=[[pid(columns[j].get(i,z))for j in selected]for i in eq];targetids=[[pid(tar.get(i,z))for tar in targets]for i in eq];inputs=[source,prior,'certificates/first_I_diagonal_adapted_five_original_Q15_J_closed_real_components_necessary_all_closed.json.gz'];pins={path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in inputs};meta={'status':'EXACT_POLAR_CURVE_BETA_SOURCE_FINITE_SELECTOR_NOT_PROOF','point':point,'variant':variant,'N':N,'rank':rank,'actual_source_column_indices':selected,'actual_source_labels':[labels[j]for j in selected],'actual_phase_equations':[list(m5[i])for i in eq],'actual_only_workingunit_division_ledger':ledger,'actual_beta_unit_bridge':'betaOriginal=(D/s)*Hinvrow4*xi;s-clearingpowersandknownunitnormalizationspreservenonzero;bothybranchesbyglobalJclosedrealQ30necessity165.','native_products':products,'native_max_degree':maxdegree,'native_max_bits':maxbits,'matrix_source_s_degree':max(q.degree()for q in polys),'seconds':time.monotonic()-st};(ROOT/f'work/recognition_polar_curve_{point}_{variant}_matrix.json').write_text(json.dumps(meta,indent=2)+'\n');signal.alarm(0);print('PASS_POLAR_CURVE_BETA_MATRIX',point,variant,'N',N,'degree',meta['matrix_source_s_degree'],'products',products,'seconds',time.monotonic()-st,flush=True);return {'N':N,'polys':polys,'matrixids':matrixids,'targetids':targetids,'variables':[[j,0,0]for j in range(N)],'pinned_inputs':pins,'field_metadata':meta,'all_columns':columns,'all_targets':targets,'phase_monomials':m5,'primitive_Q':quads,'primitive_Pf':pf,'primitive_P':P}
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--point',choices=['rm1','rsm1'],default='rm1');ap.add_argument('--variant',default='forward');a=ap.parse_args();build(a.point,a.variant)
