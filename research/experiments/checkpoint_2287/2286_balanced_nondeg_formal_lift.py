import runpy,json,itertools,time
from pathlib import Path
ns=runpy.run_path('work/2283_balanced_nondeg_seed_jacobian.py');globals().update(ns)
MAX_DEGREE=4
origin=(0,0,0);units=[(1,0,0),(0,1,0),(0,0,1)]
def addmon(a,b):return tuple(x+y for x,y in zip(a,b))
def submon(a,b):
 out=tuple(x-y for x,y in zip(a,b));return out if min(out)>=0 else None
def monomials(n):return[(a,b,n-a-b)for a in range(n+1)for b in range(n-a+1)]
coef_arrays={}
for i,row in enumerate(NK.tolist()):
 for j,expr in enumerate(row):
  if not expr:continue
  for mon,cq in s.Poly(expr,*parameters,domain=s.QQ).terms():
   if mon not in coef_arrays:coef_arrays[mon]=[[K.zero]*12 for _ in range(66)]
   coef_arrays[mon][i][j]=K.convert(cq)
Ncoef={mon:DM(rows,(66,12),K)for mon,rows in coef_arrays.items()};_,pick=relative.transpose().rref();pick=list(pick);assert len(pick)==11;LI=relative.extract(pick,range(11)).inv();lift1=-LI*J.extract(pick,range(11,14));assert(relative*lift1+J.extract(range(15),range(11,14))).is_zero_matrix
vcoef={origin:vK};Ccoef={origin:C0};Acoef={origin:AK};Bcoef={origin:DM.zeros((6,6),K)};Hcoef={origin:AK.inv()}
for i,mon in enumerate(units):
 vc=lift1.extract(range(11),[i]).vstack(DM.zeros((1,1),K));vcoef[mon]=vc;CV=Ncoef[origin]*vc+Ncoef.get(mon,DM.zeros((66,12),K))*vK;CM=alternating([row[0]for row in CV.to_list()]);Ccoef[mon]=CM;Acoef[mon]=CM.extract(range(6),range(6));Bcoef[mon]=CM.extract(range(6),range(12))*U;assert(U.transpose()*CM*U).is_zero_matrix
records=[]
for degree in range(2,MAX_DEGREE+1):
 # Inverse A-series to the only order needed, since B(0)=0.
 for mon in monomials(degree-2):
  if mon in Hcoef:continue
  total=DM.zeros((6,6),K)
  for aa,MA in Acoef.items():
   if aa==origin:continue
   bb=submon(mon,aa)
   if bb is not None and bb in Hcoef:total=total+MA*Hcoef[bb]
  Hcoef[mon]=-Hcoef[origin]*total
 pending=[];nonzero=[]
 for mon in monomials(degree):
  CV=DM.zeros((66,1),K)
  for aa,NN in Ncoef.items():
   bb=submon(mon,aa)
   if bb is not None and bb in vcoef:CV=CV+NN*vcoef[bb]
  CM=alternating([row[0]for row in CV.to_list()]);S=U.transpose()*CM*U
  for aa,BB in Bcoef.items():
   if aa==origin:continue
   for cc,BC in Bcoef.items():
    if cc==origin:continue
    bb=submon(mon,addmon(aa,cc))
    if bb is not None and bb in Hcoef:S=S+BB.transpose()*Hcoef[bb]*BC
  rawS=S.to_list();assert S.add(S.transpose()).is_zero_matrix;rhs=DM([[rawS[i][j]]for i,j in itertools.combinations(range(6),2)],(15,1),K);vnew=-LI*rhs.extract(pick,[0]);residual=relative*vnew+rhs
  if not residual.is_zero_matrix:nonzero.append({'monomial':mon,'residual':[str(K.to_sympy(row[0]))for row in residual.to_list()]})
  pending.append((mon,vnew,CM))
 print('FORMAL_LIFT_ORDER',degree,'MONOMIALS',len(pending),'OBSTRUCTED',len(nonzero),flush=True);record={'degree':degree,'parameter_monomials':len(pending),'obstructions':nonzero};records.append(record)
 if nonzero:break
 for mon,vnew,CM in pending:
  vc=vnew.vstack(DM.zeros((1,1),K));vcoef[mon]=vc;full=CM+alternating([row[0]for row in(Ncoef[origin]*vc).to_list()]);Ccoef[mon]=full;Acoef[mon]=full.extract(range(6),range(6));Bcoef[mon]=full.extract(range(6),range(12))*U
 Path('work/2286_balanced_nondeg_formal_lift.json').write_text(json.dumps({'scope':'FINITEFORMALORDERS ONLY;noall-ordersfamilyexistenceclaim','records':records,'solved_top_coefficients':{str(mon):[str(K.to_sympy(row[0]))for row in vv.to_list()]for mon,vv in vcoef.items()}},indent=2)+'\n')
Path('work/2286_balanced_nondeg_formal_lift_summary.json').write_text(json.dumps({'scope':'FiniteordersONLY','records':records},indent=2)+'\n')
