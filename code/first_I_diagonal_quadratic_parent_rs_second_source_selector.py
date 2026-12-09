"""Finite Schur streaming with source pivots only; no large dense matrix.

Store RREF only on unpivoted source and target columns. Thus every
allocated matrix <=2m cells even when unknown-count squared exceeds it.
Finite guide only;120s per matrix stage/600s/2GiB,no charzero claim.
"""
import json,resource,signal,sys,time,gzip,hashlib
from flint import fmpq,nmod_mat,nmod_poly
from first_I_reflected_regular_points import ROOT

def run(Nbudget=14,which="165"):
 D=0;Adeg=0
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/quadratic_parent_rs_unit_congruence_full495_first_complete.json'));p=1009;sv=2
 def specialize(row):
  out=[]
  for m,co in row:
   values={}
   for a,b,c in co:
    q=fmpq(c);values[a]=(values.get(a,0)+int(q.numerator)%p*pow(int(q.denominator)%p,-1,p)*pow(sv,b,p))%p
   out.append([m,[[a,0,str(v)]for a,v in sorted(values.items())if v]])
  return out
 def loadrow(rec):
  raw=(ROOT/rec['path']).read_bytes();assert hashlib.sha256(raw).hexdigest()==rec['sha256'];return specialize(json.loads(gzip.decompress(raw))['actual_unit_normalized_phase_coefficients'])
 assert len(s['row_files'])>=165
 targetdata={'actual_unit_normalized_targets':[specialize(s['actual_unit_normalized_original_P_L_targets'][i])for i in [0,2]]}
 degrees=[];tdegrees=[]
 for rec in s['row_files']:
  row=loadrow(rec);degrees.append(max(aa for m,co in row for aa,bb,c in co));tdegrees.append(max(bb for m,co in row for aa,bb,c in co))
 Adeg=max(tdegrees)+D-max(bb for row in targetdata['actual_unit_normalized_targets']for m,co in row for aa,bb,c in co);assert Adeg>=0
 def nshifts(i):return range(max(Nbudget-degrees[i]+1,0))
 variables=sorted([(i,aa,bb)for i,nn in enumerate(degrees)for aa in nshifts(i)for bb in range(D+1)],key=lambda v:(v[1]+v[2],degrees[v[0]],-v[0]));index={v:i for i,v in enumerate(variables)};ns=len(variables);nt=len(targetdata['actual_unit_normalized_targets']);nw=nt*(Adeg+1);equations={}
 def ev(c):q=fmpq(c);return int(q.numerator)%p*pow(int(q.denominator)%p,-1,p)%p
 for i,rec in enumerate(s['row_files']):
  for m,co in loadrow(rec):
   for a,b,c in co:
    value=ev(c)
    if value:
     for aa in nshifts(i):
      for bb in range(D+1):equations.setdefault((tuple(m),a+aa,b+bb),{})[index[(i,aa,bb)]]=value
 for h,row in enumerate(targetdata['actual_unit_normalized_targets']):
  for m,co in row:
   for a,b,c in co:
    value=ev(c)
    if value:
     for shift in range(Adeg+1):equations.setdefault((tuple(m),a,b+shift),{})[ns+h*(Adeg+1)+shift]=-value%p
 print('GENERAL_QUADRATIC_RS_S3_SCHUR_INPUT','variables',ns,'equations',len(equations),'seconds',time.monotonic()-st,flush=True)
 labels=sorted(equations,key=lambda lab:(len(equations[lab]),lab));free=list(range(ns));piv=[];selected=[];E=nmod_mat(0,ns+nw,p);C=nmod_mat(0,nw,p);target_indices=list(range(ns,ns+nw));maxcells=0
 def mat(rows,ncols=None):
  nonlocal maxcells
  if not rows:return nmod_mat(0,ncols or 0,p)
  assert len(rows)*len(rows[0])<=2000000;maxcells=max(maxcells,len(rows)*len(rows[0]));return nmod_mat(rows,p)
 for begin in range(0,len(labels),64):
  signal.alarm(120);ids=list(range(begin,min(begin+64,len(labels))));oldfree=free[:];allfree=oldfree+target_indices;BT=mat([[equations[labels[i]].get(j,0)for j in allfree]for i in ids]);N=len(ids);nf=len(oldfree)
  if piv:BT-=mat([[equations[labels[i]].get(j,0)for j in piv]for i in ids])*E
  S=mat([[int(BT[i,j])for j in range(nf)]for i in range(N)]);RT,rank=S.transpose().rref();chosen=[next(j for j in range(N)if RT[i,j])for i in range(rank)]
  if rank:
   X,rr=mat([[int(BT[i,j])for j in range(nf+nw)]for i in chosen]).rref();assert rr==rank;newp=[next(j for j in range(nf+nw)if X[i,j])for i in range(rank)];assert all(j<nf for j in newp);keep=[j for j in range(nf+nw)if j not in newp];Y=mat([[int(X[i,j])for j in keep]for i in range(rank)]);oldE=mat([[int(E[i,j])for j in keep]for i in range(len(piv))],len(keep))
   if piv:oldE-=mat([[int(E[i,j])for j in newp]for i in range(len(piv))])*Y
   E=mat([[int(oldE[i,j])for j in range(len(keep))]for i in range(len(piv))]+[[int(Y[i,j])for j in range(len(keep))]for i in range(rank)]);T=mat([[int(BT[i,nf+j])for j in range(nw)]for i in range(N)])-mat([[int(BT[i,j])for j in newp]for i in range(N)])*mat([[int(X[i,nf+j])for j in range(nw)]for i in range(rank)]);piv.extend(oldfree[j]for j in newp);selected.extend(ids[i]for i in chosen);free=[oldfree[j]for j in range(nf)if j not in newp]
  else:T=mat([[int(BT[i,nf+j])for j in range(nw)]for i in range(N)])
  CC=mat([[int(C[i,j])for j in range(nw)]for i in range(C.nrows())]+[[int(T[i,j])for j in range(nw)]for i in range(N)]);CC,cr=CC.rref();C=mat([[int(CC[i,j])for j in range(nw)]for i in range(cr)],nw)
  if begin%512==0:print('FINITE_GENERAL_QUADRATIC_RS_S3_SCHUR_STREAM',D,begin+N,'of',len(labels),'source_rank',len(piv),'compat_rank',cr,'tail_cells',E.nrows()*E.ncols(),'seconds',time.monotonic()-st,flush=True)
  assert time.monotonic()-st<600
 compat=[[int(C[i,h*(Adeg+1)+k])for k in range(Adeg+1)]for i in range(C.nrows())for h in range(nt)];CC,cr=mat(compat,Adeg+1).rref();cp=[next(j for j in range(Adeg+1)if CC[i,j])for i in range(cr)];ann=[]
 for j in range(Adeg+1):
  if j in cp:continue
  v=[0]*(Adeg+1);v[j]=1
  for i,k in enumerate(cp):v[k]=-int(CC[i,j])%p
  ann.append({'coefficients':v,'factorization':str(nmod_poly(v,p).factor())})
 original_rank=len(piv);original_selected=selected[:];active_support=[];individual=[];selectors=[];nf=len(free)
 def annihilator(rows):
  RR,rk=mat(rows,Adeg+1).rref();pp=[next(j for j in range(Adeg+1)if RR[i,j])for i in range(rk)];out=[]
  for j in range(Adeg+1):
   if j in pp:continue
   v=[0]*(Adeg+1);v[j]=1
   for i,k in enumerate(pp):v[k]=-int(RR[i,j])%p
   out.append({'coefficients':v,'factorization':str(nmod_poly(v,p).factor())})
  return out
 def selectrows(active):
  chosen=[];cursor=0;width0=len(active);maxrows0=2000000//width0
  while cursor<len(original_selected):
   take=min(128,len(original_selected)-cursor,maxrows0-len(chosen));assert take>0;actual=chosen+original_selected[cursor:cursor+take];AA=mat([[equations[labels[i]].get(j,0)for j in active]for i in actual]);R0,r0=AA.transpose().rref();cc0=[next(j for j in range(len(actual))if R0[i,j])for i in range(r0)];chosen=[actual[j]for j in cc0];cursor+=take
  assert len(chosen)==len(active);return chosen
 for h in range(nt):
  ah=annihilator([[int(C[i,h*(Adeg+1)+k])for k in range(Adeg+1)]for i in range(C.nrows())]);individual.append(ah)
  if not ah:continue
  qh=ah[0]['coefficients'];active=[col for i,col in enumerate(piv)if sum(int(E[i,nf+h*(Adeg+1)+k])*qh[k]for k in range(Adeg+1))%p];sel={'target_index':h,'annihilator':ah[0],'active_source_variable_indices':active,'active_count':len(active)}
  print('FINITE_NT_INDIVIDUAL_ANN',h,ah[0],'active',len(active),flush=True)
  if active and len(active)**2<=2000000:
   chosen=selectrows(active);sel['actual_selected_coefficient_equations']=[[list(labels[i][0]),labels[i][1],labels[i][2]]for i in chosen]
  selectors.append(sel)
 if len(selectors)==nt:
  active=sorted(set(col for sel in selectors for col in sel['active_source_variable_indices']));print('FINITE_NT_UNION_POSITIVE_SUPPORT',len(active),'of',original_rank,flush=True)
  if active and len(active)**2<=2000000:piv=active;selected=selectrows(active)
 out={'status':'FINITE_CIRCLE_SOURCE_PIVOT_SCHUR_STREAM_GUIDE_ONLY','p':p,'t_weight_degree':D,'old165_n_total_coefficient_degree_budget':Nbudget,'new330_n_shift_rule':'constantOnly','actual_Pf_nshift_tshift_variables':variables,'maximum_annihilator_degree':Adeg,'source_coefficient_rank':len(piv),'unpruned_source_coefficient_rank':original_rank,'candidate_finite_positive_support':active_support,'individual_target_annihilators':individual,'individual_target_positive_selectors':selectors,'source_square_variable_indices':piv,'source_square_coefficient_equations':[[list(labels[i][0]),labels[i][1],labels[i][2]]for i in selected],'common_annihilators':ann,'largest_allocated_matrix_cells':maxcells,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/f'work/quadratic_parent_rs_second_s2_rbudget{Nbudget}_reverse_lowweight_schur_finite_probe.json').write_text(json.dumps(out,indent=2)+'\n');print('FINITE_GENERAL_QUADRATIC_RS_S3_SCHUR_RESULT',D,'rank',len(piv),'ann',ann,'seconds',time.monotonic()-st,flush=True);return out

if __name__=='__main__':run(int(sys.argv[1])if len(sys.argv)>1 else 14,sys.argv[2]if len(sys.argv)>2 else'165')
