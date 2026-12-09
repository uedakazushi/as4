"""Two whole three-parameter non-split graph blocks of the Fermat-net projection."""
import hashlib,json
from itertools import product
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from scalar_quarter_fixed_projection_cas import necessary_chart
from exact_multivariate_hilbert import hilbert
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_onepoint_fermat_graph_blocks_excluded'
a,b,c,d=Y
supports=[v for v in product([0,1],repeat=3) if any(v)]
records=[];nullities=[]
# Independent torus characters normalize all nonzero entries of either block.
ABC=s.Matrix([[-1,1,1],[1,-1,1],[1,1,-1]])
DEF=s.Matrix([[0,0,1],[1,0,0],[0,1,0]])
assert ABC.det()==4 and DEF.det()==1
for A,B,C in supports:
 D=reconstruct([a*b+A*c*d,a*c+B*b*d,a*d+C*b*c,b*b,c*c,d*d],bordered=False)
 assert D['SS_Pfaffian']==0
 nullities.append({'ABC':[A,B,C],'kernel_dimension':D['kernel'].cols})
 print('ABC whole nonzero support',A,B,C,'SSzero',flush=True)
for dd,ee,ff in supports:
 data=reconstruct([a*b,a*c+dd*c*d,a*d+ee*b*d+ff*c*d,b*b,c*c,d*d],bordered=False);v=data['symbols']
 # Explicit bad Ore-extension relations, with a unit six-row minor.
 R=s.zeros(16,6)
 for col,j in enumerate([1,2,3]):R[5*j,col]=1;R[4*j,col+3]=1;R[j,col+3]=s.I
 for col,j,k,co in [(4,2,3,dd),(5,3,1,ee),(5,3,2,ff)]:
  R[4*j+k,col]+=co;R[4*k+j,col]+=s.I*co
 lead=[5,10,15,4,8,12];assert R[lead,:]==s.eye(6)
 C=s.zeros(12)
 for co,(j,k) in zip(data['kernel']*s.Matrix(v),PAIRS):C[j,k]=co;C[k,j]=-co
 W=data['frame']*C*data['frame'].T
 error=(W-R*W[lead,:]).applyfunc(s.expand)
 coefficients=s.Matrix([[s.expand(t).coeff(x) for x in v] for t in error])
 coeff=coefficients.applyfunc(s.re).col_join(coefficients.applyfunc(s.im));rr,piv=coeff.rref()
 targets=[sum(rr[j,k]*v[k] for k in range(len(v))) for j in range(len(piv))]
 assert len(targets)==6
 name='DEF_'+''.join(map(str,(dd,ee,ff)))
 record=necessary_chart(data,{},targets,name,SLUG,'FERMAT_GRAPH_BLOCK_NECESSITY_PASS',timeout=90)
 # The rank-six image equals R: inclusion from the primitive QQ chart, dimensions from SS.
 # R contains b^2,c^2,d^2, so its quadratic dual has a polynomial quotient and is infinite.
 K=s.QQ_I;relations=[[(j,k,K.from_sympy(R[4*j+k,col])) for j,k in product(range(4),repeat=2) if R[4*j+k,col]!=0] for col in range(6)]
 dims,stages=hilbert(relations,K,3);assert dims==[1,4,10,22]
 record.update({'DEF':[dd,ee,ff],'cubic_dimensions':dims,'stages':stages,'necessary_linear_rank':len(targets)})
 records.append(record)
# The explicit skew derivation respects all three square relations, at every parameter value.
x,L=s.symbols('x L',commutative=False)
assert s.expand(s.I*x*(s.I*x*L-L*x)+(s.I*x*L-L*x)*x)==-x*x*L-L*x*x
report={'status':'PASS','scope':'Fermat-net one-point graph U=[ab+Acd,ac+Bbd+Dcd,ad+Cbc+Ebd+Fcd,bb,cc,dd].',
 'conclusion':'No regular targets if (A,B,C)!=0 and D=E=F=0,or if A=B=C=0 and (D,E,F)!=0. Origin is the already classified split projection.',
 'whole_parameter_coverage':'Independent diagonal characters normalize each active entry to1;all seven supports of both blocks checked.',
 'ABC_character_determinant':4,'DEF_character_determinant':1,'ABC_full_kernels':nullities,'DEF_strict_QQ_charts':records,
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['Mixed ABC/DEF graphs and other non-split one-point projections are not classified by this theorem;global goal/audits remain open.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS both whole nonzero Fermat graph blocks: seven SS exclusions,seven primitive QQ square obstructions',flush=True)
