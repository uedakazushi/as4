from pathlib import Path
import json,itertools,functools,sys,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code');from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from exact_multivariate_hilbert import hilbert
st=time.monotonic();sgn=int(sys.argv[1])if len(sys.argv)>1 else 1;tsgn=int(sys.argv[2])if len(sys.argv)>2 else 1
class QQ:
 zero=fmpq(0);one=fmpq(1)
 def __call__(self,v):return fmpq(v)
Q=QQ();G=NativeQuadraticFunctionField(Q,-1);F=NativeQuadraticFunctionField(G,2);Z,O=F.zero,F.one;ii=NativeQuadraticFraction(F,G.generator,G.zero);aa=tsgn*F.generator;ell=(-2+4*sgn*ii)/5;assert 5*ell*ell+4*ell+4==Z
V=[Z]*12;V[1]=ell;V[2]=3*aa*(3*ell+2)/4;V[8]=O;V[9]=aa*(ell+6)/8
D=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());pc=fmpq_mpoly_ctx.get(('x','y','t'))
def ev(ss):
 z=Z
 for ex,c in fmpq_mpoly(ss,pc).to_dict().items():
  if ex[0]or ex[1]:continue
  z+=F(c)*aa**int(ex[2])
 return z
C=[[Z]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 q=sum((ev(ss)*V[k]for k,ss in enumerate(row)if ss!='0'),Z);C[i][j]=q;C[j][i]=-q
@functools.cache
def pf(ix):
 if not ix:return O
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),Z)
P=pf(tuple(range(6)));assert P
for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j))
LV=[sum((ev(ss)*V[j]for j,ss in enumerate(row)if ss!='0'),Z)for row in D['linear_rows']];assert not LV[0]and not LV[2]and LV[1]
LL=[[Z]*12 for _ in range(16)];half=O/2
for col,terms in enumerate([[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-O)],[(11,half),(14,half)],[(15,O),(2,-half),(8,-half)],[(5,O),(10,O),(6,aa/2),(9,aa/2)]]):
 for row,c in terms:LL[row][col]=c
for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):LL[4*i+j][col]=ii;LL[4*j+i][col]=-ii
FC=[[sum((LL[i][j]*C[j][k]for j in range(12)),Z)for k in range(12)]for i in range(16)];WW=[[sum((FC[i][k]*LL[j][k]for k in range(12)),Z)for j in range(16)]for i in range(16)];W=[co for row in WW for co in row]
for word in itertools.product(range(4),repeat=4):
 ix=64*word[0]+16*word[1]+4*word[2]+word[3];lw=word[1:]+word[:1];jj=64*lw[0]+16*lw[1]+4*lw[2]+lw[3];assert not W[ix]+ii*W[jj]
R=[[FC[i][j]for i in range(16)]for j in range(6)]
def ser(c):return [str(c.a.a),str(c.a.b),str(c.b.a),str(c.b.b)]
rep={'scope':'One explicit original critical t=sqrt2 rank6/Punit candidate, violatesL1, NOASassertionyet','field':'QQ(i,sqrt2)','basis':['1','i','sqrt2','i*sqrt2'],'V':[ser(c)for c in V],'P':ser(P),'linear_values':[ser(c)for c in LV],'C_upper':[ser(C[i][j])for i,j in itertools.combinations(range(12),2)],'relations':[[ser(c)for c in row]for row in R],'W':[ser(c)for c in W]};Path('work/4016_critical_extra_'+str(sgn)+'_'+str(tsgn)+'.json').write_text(json.dumps(rep,indent=2)+'\n');print('EXACT_ORIGINAL_EXTRA_CANDIDATE_ALL15_PF_AND256_CYCLIC_PASS',time.monotonic()-st,flush=True);rels=[[(j//4,j%4,c)for j,c in enumerate(row)if c]for row in R];dims,stages=hilbert(rels,F,4);rep.update({'hilbert_through4':dims,'growth_stages':stages,'seconds':time.monotonic()-st});Path('work/4016_critical_extra_'+str(sgn)+'_'+str(tsgn)+'.json').write_text(json.dumps(rep,indent=2)+'\n');print('EXACT_EXTRA_HILBERT',dims,time.monotonic()-st,flush=True)
