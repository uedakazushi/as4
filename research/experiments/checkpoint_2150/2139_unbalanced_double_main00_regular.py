from pathlib import Path
ns={};exec(Path('work/2136_unbalanced_double_main00_candidate.py').read_text().split('expected=s.zeros')[0],ns);s=ns['s'];K=ns['K'];DM=ns['DM'];itertools=ns['itertools'];R=ns['R'];C=ns['CC'];frame=DM.from_Matrix(ns['frame']).convert_to(K);zeta=K.from_sympy((1+s.I)/s.sqrt(2));ii=K.from_sympy(s.I);ss=K.from_sympy(s.sqrt(2));one=K.one;zero=K.zero
rules={(0,0):{(4,):one},(1,1):{(5,):one},(2,2):{(3,3):-one},(2,3):{(3,2):one,(4,):one/ss},(0,2):{(2,0):ii,(5,):one-ii},(0,3):{(3,0):-ii},(1,2):{(3,1):-zeta},(1,3):{(2,1):zeta}}
# Original six relations coincide with the short formulas, exactly in the algebraic field.
short=[{(1,2):one,(3,1):zeta},{(1,3):one,(2,1):-zeta},{(0,0):one,(2,3):-ss,(3,2):ss},{(0,2):one,(2,0):-ii,(1,1):-(one-ii)},{(0,3):one,(3,0):ii},{(2,2):one,(3,3):one}];RM=DM([[rr.get((i,j),zero) for rr in short] for i,j in itertools.product(range(4),repeat=2)],(16,6),K);assert RM.rank()==6 and RM.hstack(R).rank()==6
chars=[[one,-ii,-one,-one],[ii,one,-ii,-ii]]
# Check the original cubic relation space before adding normality relations to the lift.
rels=[]
for rr in short:
 for j in range(4):
  for side in [0,1]:
   row=[zero]*64
   for word,co in rr.items():
    ww=(j,)+word if side==0 else word+(j,);row[16*ww[0]+4*ww[1]+ww[2]]+=co
   rels.append(row)
A=DM(rels,(48,64),K);assert A.rank()==44
for qidx,letter in enumerate([0,1]):
 for j in range(4):
  row=[zero]*64;row[16*letter+4*letter+j]+=one;row[16*j+4*letter+letter]-=chars[qidx][j];assert A.vstack(DM([row],(1,64),K)).rank()==44
for k in range(2):
 for j in range(4):rules[(4+k,j)]={(j,4+k):chars[k][j]}
rules[(5,4)]={(4,5):-one};weights=[1,1,1,1,2,2];rank={3:0,2:1,1:2,0:3,4:4,5:5};key=lambda ww:(sum(weights[j] for j in ww),len(ww),tuple(rank[j] for j in ww));assert all(key(ww)<key(lead) for lead,rhs in rules.items() for ww in rhs)
def nf(poly):
 pending={ww:co for ww,co in poly.items() if co};out={}
 while pending:
  word=max(pending,key=key);co=pending.pop(word);hit=next((j for j in range(len(word)-1) if word[j:j+2] in rules),None)
  if hit is None:out[word]=out.get(word,zero)+co;continue
  for replacement,cc in rules[word[hit:hit+2]].items():
   target=word[:hit]+replacement+word[hit+2:];value=pending.get(target,zero)+co*cc
   if value:pending[target]=value
   else:pending.pop(target,None)
 return {ww:co for ww,co in out.items() if co}
critical=[]
for i,j,k in itertools.product(range(6),repeat=3):
 if (i,j) not in rules or (j,k) not in rules:continue
 pp={}
 for ww,co in rules[i,j].items():pp[ww+(k,)]=pp.get(ww+(k,),zero)+co
 for ww,co in rules[j,k].items():pp[(i,)+ww]=pp.get((i,)+ww,zero)-co
 rem=nf(pp)
 if rem:print('LIFT_FAIL',(i,j,k),{str(w):str(K.to_sympy(co)) for w,co in rem.items()},flush=True)
 assert not rem;critical.append([i,j,k])
print('LIFT_ALL_OVERLAPS_PASS',len(critical),flush=True)
from exact_multivariate_hilbert import hilbert
orth=RM.transpose().nullspace().to_list();dual=[[(i,j,rr[4*i+j]) for i,j in itertools.product(range(4),repeat=2) if rr[4*i+j]] for rr in orth];H,_=hilbert(dual,K,5);assert H==[1,4,6,4,1,0];print('DUAL_14641_ZERO5_PASS',flush=True)
W=frame.matmul(C).matmul(frame.transpose());wl=[co for row in W.to_list() for co in row];flat=DM([[wl[64*i+j] for j in range(64)] for i in range(4)],(4,64),K);assert flat.rank()==4 and W.rank()==6
print('FROBENIUS_FLATTENINGS_PASS',flush=True);report={'status':'PASS_FIXED_REGULARITY_COMPUTATIONS','scope':'Only the explicit U21 main00 candidate v0=-2,v4=i*sqrt2,v5=v11=1; no whole U21 classification.','lift_critical_count':len(critical),'cubic_normality_checked_in_original_relations':True,'dual_H':H,'outer_rank':4,'middle_rank':6,'normal_quadrics':['a²','b²'],'proof_argument':'PBWlift gives originalA HS4,normalregulara²,b²;quotientBquadraticPBW. Established dual-normal-quadric lemma plusE14641forcesdualregularsequence,CassidySheltondescent givesE/A Koszul. Eperfectpairings=>AS4.','rules':[{'lead':list(lead),'rhs':[[list(ww),str(K.to_sympy(co))] for ww,co in rhs.items()]} for lead,rhs in rules.items()]};Path('work/2139_unbalanced_double_main00_regular.json').write_text(__import__('json').dumps(report,indent=2)+'\n');print('FIXED_U21_MAIN00_AS4_REGULARITY_COMPUTATIONS_PASS',flush=True)
