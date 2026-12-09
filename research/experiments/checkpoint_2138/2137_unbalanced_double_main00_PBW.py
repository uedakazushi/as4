from pathlib import Path
ns={};exec(Path('work/2136_unbalanced_double_main00_candidate.py').read_text().split('expected=s.zeros')[0],ns);R=ns['R'];K=ns['K'];s=ns['s'];itertools=ns['itertools'];DM=ns['DM'];M=R.transpose().to_list();report=[]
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
 bad=[];critical=[]
 for i,j,k in itertools.product(range(4),repeat=3):
  if (i,j) not in rules or (j,k) not in rules:continue
  pp={}
  for ww,co in rules[i,j].items():pp[ww+(k,)]=pp.get(ww+(k,),K.zero)+co
  for ww,co in rules[j,k].items():pp[(i,)+ww]=pp.get((i,)+ww,K.zero)-co
  if nf(pp):bad.append([i,j,k])
  critical.append([i,j,k])
 print('PBW_ORDER',order,'BAD',bad,flush=True)
 if not bad:
  W=ns['DM'].from_Matrix(ns['frame']).convert_to(K).matmul(ns['CC']).matmul(ns['DM'].from_Matrix(ns['frame']).convert_to(K).transpose());wl=[co for row in W.to_list() for co in row];flat=DM([[wl[64*i+j] for j in range(64)] for i in range(4)],(4,64),K);assert flat.rank()==4
  report.append({'order':order,'critical':critical,'outer_rank':4,'rules':[{'lead':lead,'rhs':[[word,str(K.to_sympy(co))] for word,co in rr.items()]} for lead,rr in rules.items()]});print('PBW_AS4_FIXED_CANDIDATE_PASS',flush=True);break
Path('work/2137_unbalanced_double_main00_PBW.json').write_text(__import__('json').dumps(report,indent=2)+'\n');print('PBW_FOUND',len(report),flush=True)
