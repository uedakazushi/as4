"""Actual allparameter three-phase Q30/Pf15/P and 4 coniccomponents.
Conditionalonprovedplane;no AS classification assertedbyinputalone.
Onlyworkingunits divided;100degree/40000bit/1mproducts/120s/600s/2GiB.
"""
import hashlib,itertools,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
SOURCE='research_inputs/first_I_diagonal_global_real_Q30_and_Pf15_normalized_phase4_polynomial_source.json.gz'
TARGET='research_inputs/first_I_diagonal_constructed_plane_two_conic_targets_original_coordinates.json.gz'
def build():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=archive(SOURCE)['record'];target=archive(TARGET)['record'];C=fmpq_mpoly_ctx.get(('r','s'));r,s=C.gens();units=[r,s,s-1,s+1,r*r*s-1,r*r*s+3];products=0;maxdeg=[0,0];maxbits=0;ledger=[]
 def bound(p):
  nonlocal maxbits
  dd=p.to_dict();assert len(dd)<=100000
  for j,d in enumerate(p.degrees()):maxdeg[j]=max(maxdeg[j],int(d));assert d<=100
  for c in dd.values():maxbits=max(maxbits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());assert maxbits<=40000
  return p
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
     if G.is_constant():break
    if G.is_constant():break
    new={}
    for m,p in row.items():assert not p%G;new[m]=bound(p//G);assert mul(new[m],G)==p
    assert not U%G and mul(U//G,G)==U;row=new;rec.append([k,str(G)])
   else:raise AssertionError('100workingunitdivisions')
  lc=next(iter(next(iter(row.values())).to_dict().values()));assert lc;row={m:bound(p/lc)for m,p in row.items()};rec.append(['nonzeroQQscale',str(lc)]);ledger.append([label,rec]);return row
 def dec(co):return C.from_dict({(a,b):fmpq(c)for a,b,c in co})
 m4five=src['phase4_monomials'];m2=[tuple(v.count(i)for i in range(3))for v in itertools.combinations_with_replacement(range(3),2)];m3=[tuple(v.count(i)for i in range(3))for v in itertools.combinations_with_replacement(range(3),3)];m1=[tuple(int(i==j)for i in range(3))for j in range(3)];m5=[tuple(v.count(i)for i in range(3))for v in itertools.combinations_with_replacement(range(3),5)];idx={m:j for j,m in enumerate(m5)};quads=[]
 for i in range(30):
  row={}
  for j,co in src['actual_columns'][15*i]:
   mon=list(m4five[j]);mon[0]-=2;assert min(mon)>=0
   if not any(mon[3:]):row[tuple(mon[:3])]=dec(co)
  quads.append(normalize(row,['Qreal',i]))
 pf=[]
 for i,raw in enumerate(src['actual_columns'][450:]):pf.append(normalize({tuple(m4five[j][:3]):dec(co)for j,co in raw if not any(m4five[j][3:])},['Pf',i]))
 P={}
 for j,co in src['actual_targets_P_ell_m'][0]:
  mon=list(m4five[j]);mon[3]-=1;assert min(mon)>=0
  if not any(mon[3:]):P[tuple(mon[:3])]=dec(co)
 P=normalize(P,['P']);conics=[];targetlabels=[]
 for part in[0,1]:
  for i,raw in enumerate(target['actual_conic_targets_both_y_components']):
   row={}
   for(a,b),pair in zip(target['actual_three_phase_quadratic_monomial_pairs'],raw):
    co=pair[part];assert not co['imag']and co['den']==[[[0,0],'1']];mon=tuple(int(a==j)+int(b==j)for j in range(3));row[mon]=C.from_dict({tuple(m):fmpq(v)for m,v in co['real']})
   conics.append(normalize(row,['actualconic',i,'real_y_component',part]));targetlabels.append([i,part])
 columns=[];labels=[]
 for i,row in enumerate(quads):
  for mon in m3:columns.append({idx[tuple(a+b for a,b in zip(m,mon))]:p for m,p in row.items()});labels.append(['Qreal',i,list(mon)])
 for i,row in enumerate(pf):
  for mon in m1:columns.append({idx[tuple(a+b for a,b in zip(m,mon))]:p for m,p in row.items()});labels.append(['Pf',i,list(mon)])
 targets=[]
 for row in conics:
  out={}
  for m,p in P.items():
   for mon,q in row.items():j=idx[tuple(a+b for a,b in zip(m,mon))];out[j]=bound(out.get(j,C.constant(0))+mul(p,q))
  targets.append(out)
 p=1009
 def ev(poly):return sum(int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)*pow(2,a,p)*pow(4,b,p)for(a,b),c in poly.to_dict().items())%p
 qq=[[ev(row.get(m,C.constant(0)))for m in m2]for row in quads];degrees=[max((max(map(int,q.degrees()))for q in row.values()),default=-1)for row in quads];priority=sorted(range(30),key=lambda i:(degrees[i],i));qchosen=set()
 for order in[priority,list(reversed(priority))]:RR,rk=nmod_mat([qq[i]for i in order],p).transpose().rref();qchosen.update(order[next(j for j in range(30)if RR[k,j])]for k in range(rk));assert rk<=2
 ids=[10*i+j for i in sorted(qchosen)for j in range(10)]+list(range(300,345));numeric=[[ev(col.get(j,C.constant(0)))for j in range(21)]for col in columns];rank=nmod_mat([numeric[i]for i in ids],p).rank();aug=[nmod_mat([numeric[i]for i in ids]+[[ev(tar.get(j,C.constant(0)))for j in range(21)]],p).rank()for tar in targets];assert aug==[rank]*4
 def enc(row):return[[int(m),[[int(a),int(b),str(c)]for(a,b),c in sorted(q.to_dict().items())]]for m,q in sorted(row.items())if q]
 out={'status':'ACTUAL_GLOBAL_PLANE_REAL_Q_PF_AND_P_TIMES_FOUR_CONIC_COMPONENT_TARGETS','actual_columns':[enc(row)for row in columns],'actual_source_labels':labels,'actual_targets':[enc(row)for row in targets],'actual_target_labels':targetlabels,'actual_quadrics':[enc({m2.index(m):q for m,q in row.items()})for row in quads],'actual_conics':[enc({m2.index(m):q for m,q in row.items()})for row in conics],'actual_selected_primitive_Q_indices':sorted(qchosen),'actual_selected_source_indices':ids,'finite_sanity_rank':rank,'actual_workingunit_normalizations':ledger,'actual_phase5_monomials':m5,'native_products':products,'native_max_degrees':maxdeg,'native_max_coefficient_bits':maxbits,'pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in[SOURCE,TARGET]},'scope':'Onactualconstructedtopplaneonly. BothconicsREAL/ycomponenttargets;notassumingnecessarywithoutpositiveproof. Bothybranchesafterallfourcomponentsvanish.','seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/global_constructed_plane_real_Q_Pf_conic_source.json').write_text(json.dumps(out,indent=2)+'\n');print('GLOBAL_CONIC_COMPONENT_SOURCE','selectedQ',sorted(qchosen),'selectedcolumns',len(ids),'rank',rank,'products',products,'seconds',out['seconds'],flush=True);return out
if __name__=='__main__':build()
