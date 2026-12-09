from pathlib import Path
ns={};exec(Path('work/2149_double_other_main_candidates.py').read_text().split('H,_=hilbert')[0],ns);s=ns['s'];K=ns['K'];DM=ns['DM'];itertools=ns['itertools'];oldR=ns['R'];import json
report=[];count=0
for alpha,beta in itertools.product([0,1,-1,s.I,-s.I,2,-2],repeat=2):
 S=s.Matrix([[1,alpha],[beta,1]])
 if not S.det():continue
 H=s.diag(S,s.Matrix([[1,-s.I],[1,s.I]]));G=DM.from_Matrix(s.kronecker_product(H,H)).convert_to(K);R=G.matmul(oldR);M=R.transpose().to_list()
 for order in itertools.permutations(range(4)):
  ranks={j:k for k,j in enumerate(order)};key=lambda word:tuple(ranks[j] for j in word);words=sorted(itertools.product(range(4),repeat=2),key=key,reverse=True);AA=DM([[rr[4*i+j] for i,j in words] for rr in M],(6,16),K);E,piv=AA.rref();rows=E.to_list();leads=[words[j] for j in piv];inversions={(i,j) for i,j in itertools.product(range(4),repeat=2) if ranks[i]>ranks[j]}
  if set(leads)!=inversions:continue
  rules={words[p]:{words[j]:-rows[k][j] for j in range(16) if j!=p and rows[k][j]} for k,p in enumerate(piv)}
  def nf(poly):
   pending={w:co for w,co in poly.items() if co};out={}
   while pending:
    word=max(pending,key=key);co=pending.pop(word);hit=next((j for j in range(len(word)-1) if word[j:j+2] in rules),None)
    if hit is None:out[word]=out.get(word,K.zero)+co;continue
    for replacement,cc in rules[word[hit:hit+2]].items():
     target=word[:hit]+replacement+word[hit+2:];value=pending.get(target,K.zero)+co*cc
     if value:pending[target]=value
     else:pending.pop(target,None)
   return {w:co for w,co in out.items() if co}
  bad=[]
  for i,j,k in itertools.product(range(4),repeat=3):
   if (i,j) not in rules or (j,k) not in rules:continue
   pp={}
   for ww,co in rules[i,j].items():pp[ww+(k,)]=pp.get(ww+(k,),K.zero)+co
   for ww,co in rules[j,k].items():pp[(i,)+ww]=pp.get((i,)+ww,K.zero)-co
   if nf(pp):bad.append([i,j,k])
  if not bad:
   report.append({'alpha':str(alpha),'beta':str(beta),'order':order,'H':str(H),'rules':[{'lead':lead,'rhs':[[word,str(K.to_sympy(co))]for word,co in rr.items()]}for lead,rr in rules.items()]});print('PBW_FOUND',report[-1],flush=True);break
 if report:break
 count+=1
 if count%10==0:print('BASIS_SCANNED',count,flush=True)
Path('work/2159_main10_PBW_basis_scan.json').write_text(json.dumps(report,indent=2)+'\n');print('BASIS_PBW_SCAN_DONE',count,'FOUND',len(report),flush=True)
