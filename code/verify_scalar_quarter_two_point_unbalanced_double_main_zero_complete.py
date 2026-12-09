"""Full fixed-projection AS4 classification at U21 main zero residuals."""
import json,itertools
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from scalar_quarter_fixed_projection_cas import necessary_chart
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_unbalanced_double_main_zero_complete';a,b,c,d=Y;data=reconstruct([b*c,b*d,a*a,a*c-b*b,a*d,c*c+d*d]);v=data['symbols'];assert data['kernel'].cols==12
forced=[1,2,3,6,7,8,9,10];targets=[v[j] for j in forced]+[v[0]+2*v[5],v[4]**2+2*v[5]**2];necessary=necessary_chart(data,{},targets,'all_rank6_necessary',SLUG,'DOUBLE_MAIN_ZERO_FULL_NECESSITY_QQ_PASS',timeout=60)
values={0:-2,4:s.I*s.sqrt(2),5:1,11:1};CC0=s.zeros(12)
for co,(j,k) in zip(data['kernel']*s.Matrix([values.get(j,0) for j in range(12)]),PAIRS):CC0[j,k]=co;CC0[k,j]=-co
K=s.QQ.algebraic_field(s.I,s.sqrt(2));CC=DM.from_Matrix(CC0).convert_to(K);CSS=CC.extract(range(6),range(6));T0=CC.extract(range(12),range(6)).matmul(CSS.inv());assert CC.sub(T0.matmul(CSS).matmul(T0.transpose())).is_zero_matrix;R0=DM.from_Matrix(data['frame']).convert_to(K).matmul(T0)
ns={'s':s,'K':K,'DM':DM,'itertools':itertools,'R':R0,'CC':CC,'frame':data['frame']}
s=ns['s'];K=ns['K'];DM=ns['DM'];itertools=ns['itertools'];R=ns['R'];C=ns['CC'];frame=DM.from_Matrix(ns['frame']).convert_to(K);zeta=K.from_sympy((1+s.I)/s.sqrt(2));ii=K.from_sympy(s.I);ss=K.from_sympy(s.sqrt(2));one=K.one;zero=K.zero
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
print('FROBENIUS_FLATTENINGS_PASS',flush=True);
# All normalizer characters on the ENTIRE kernel, for both components.
A0,B0=s.symbols('A B',nonzero=True);C0=B0*B0/A0
for epsilon in [1,-1]:
 frameweights=[B0*C0,epsilon*B0*C0,A0*A0,B0*B0,epsilon*A0*C0,C0*C0,A0*B0,A0*C0,epsilon*A0*C0,B0*C0,epsilon*B0*C0,epsilon*C0*C0];vw=[s.factor(frameweights[PAIRS[ix][0]]*frameweights[PAIRS[ix][1]]) for ix in data['free_rows']]
 for row,(i,j) in enumerate(PAIRS):
  for col in range(12):
   if data['kernel'][row,col]:assert s.cancel(frameweights[i]*frameweights[j]-vw[col])==0
 assert s.cancel(vw[4]/vw[5])==epsilon and s.cancel(vw[5]/vw[11])==B0**4/A0**4
x,y,z=s.symbols('x y z');plane={v[j]:{0:-2*y,4:x,5:y,11:z}.get(j,0) for j in range(12)};assert s.expand(data['SS_Pfaffian'].subs(plane,simultaneous=True)-2*x*y*z)==0
report={'status':'PASS','scope':'ENTIRE GL4 projection orbit U=<bc,bd,a²,ac-b²,ad,c²+d²>,uniformdouble-rootmainzeroresiduals,scalar +/-i,c0.',
 'classification':'Exactly ONE AS4 isomorphism class for each Nakayama sign. Full Aut=Gm x C4, all maps A*diag(1,r,r²,r²),r⁴=1. Different Nakayama signs cannot be isomorphic.',
 'relations':'bc+zeta*db,bd-zeta*cb,a²-sqrt2*(cd-dc),ac-i*ca-(1-i)*b²,ad+i*da,c²+d²;zeta=(1+i)/sqrt2',
 'full_necessary_QQ':necessary,'necessary_plane':'v0=-2v5;v1,v2,v3,v6,v7,v8,v9,v10zero;v4²+2v5²=0;P=2v4*v5*v11,allthreeunits.',
 'full_normalizer':'diag(A,B,B²/A,epsilon*B²/A),epsilon=+/-1. Complete usingintrinsicdouble/simpleSdirections/commonkernelandqnormalizationfromfullQatlas.',
 'complete_orbit_argument':'x/y changesbyepsilon; y/z changesby(B/A)^4. Bothconicbranchesareexchangedbyepsilonminus andnonzero y,z normalizebytopscale/fourthroot. Autrequiresepsilonplus,(B/A)^4=1,soGm xmu4.',
 'cubic_normality_original_quotient_rank':44,'lift_critical_count':len(critical),'dual_H':H,'outer_rank':4,'middle_rank':6,'normal_quadrics':['a²','b²'],
 'regularity_proof':'All32weightedDiamondoverlapsvanishoverQQ(i,sqrt2). NormalityalreadycheckedinoriginalA3. BasequotientBnormalwords d^n*c^epsilon*alternating(a,b),HB=(1+t)²/(1-t)²;liftbasisB*z1^p*z2^q givesHA=(1-t)^-4 andnormalregularsequence. Establisheddualnormalquadriclemma plusEdual14641forcesdualregularsequence;CassidySheltondescentgivesE/A Koszul. PerfectpairingsfromoriginalW giveAS4.',
 'rules':[{'lead':list(lead),'rhs':[[list(ww),str(K.to_sympy(co))] for ww,co in rhs.items()]} for lead,rhs in rules.items()],
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Onlythisfixedprojectionorbit;remainingU21maincurve/boundariesandotherpencils/rankdrops/generalbase/globalclassification/auditsremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE_DOUBLE_ROOT_MAIN_ZERO_ONE_AS4_CLASS_FULL_AUT_Gm_C4',flush=True)
