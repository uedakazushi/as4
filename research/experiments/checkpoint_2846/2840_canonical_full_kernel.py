from pathlib import Path
import sympy as s,json,time,sys
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();x,y,u,w=s.symbols('x y u w',real=True);xi,eta=s.symbols('xi eta',real=True);params=[x,y,u,w];ch=next(c for c in json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(co,locals={str(p):p for p in params}).subs({x:xi/y,u:1,w:0})for co in row]for row in ch['polynomial_kernel']]);weights=[5,3,4,1,2,3,5,2,3,3,4,1];ell=[-2,0,-1,-2,0,-1,-1,1,0,1,0,None];new=s.zeros(66,12);out=[]
for j in range(12):
 residues=set()
 for row,(a,b)in enumerate(PAIRS):
  co=s.expand(N[row,j]*y**(weights[a]+weights[b]-6))
  for term in s.Add.make_args(co):
   if term:residues.add(int(term.as_powers_dict().get(y,0))%3)
 assert len(residues)==1,(j,residues);residue=residues.pop()
 if ell[j]is None:ell[j]=(-residue)%3
 assert(ell[j]+residue)%3==0,(j,ell[j],residue)
 for row,(a,b)in enumerate(PAIRS):
  co=s.expand(N[row,j]*y**(weights[a]+weights[b]-6+ell[j]));answer=0
  for term in s.Add.make_args(co):
   if not term:continue
   e=int(term.as_powers_dict().get(y,0));assert e%3==0;answer+=term/y**e*eta**(e//3)
  new[row,j]=s.cancel(answer);assert s.cancel(new[row,j].subs(eta,y**3)-co)==0
 print('CANONICAL_FULL_KERNEL_COLUMN_PASS',j,'u_j=y^ell_j V_j',ell[j],flush=True)
data={'status':'EXACT_FULL_ORIGINAL_KERNEL_CANONICAL_DESCENT','parameters':['xi','eta'],'parameter_map':'xi=x*y,eta=y^3','original_coordinate_weights_ell':ell,'frame_weights':weights,'canonical_kernel':[[str(co)for co in row]for row in new.tolist()],'scope':'Full12coordinate original v_one kernel at u=1,w=0 on y nonzero, exactinvertible change, not candidate coverage.','seconds':time.monotonic()-start};Path('work/2840_canonical_full_kernel.json').write_text(json.dumps(data,indent=2)+'\n');print('FULL_CANONICAL_KERNEL_NNZ',sum(bool(c)for c in new),'DENOMINATORS',sorted({str(co.as_numer_denom()[1])for co in new}),'SECONDS',time.monotonic()-start,flush=True)
