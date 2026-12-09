"""GF discovery of linear syzygies among fifteen original border Pfaffians."""
import sys,json,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();x,y,t=s.symbols('x y t',real=True);rec=json.loads(Path('work/2282_balanced_nondeg_three_parameter_kernel.json').read_text());NK=s.Matrix([[s.sympify(co,locals={'x':x,'y':y,'t':t})for co in row]for row in rec['kernel']]);records=[];prime=1000000009
for xyz in [(0,0,0),(1,0,0),(1,2,3),(1,1,1)]:
 N=NK.subs(dict(zip([x,y,t],xyz)));native=native_pfaffians(N,(x,),());context=native['context'];border=[native['pfaffian'](tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)];generators=context.gens()[:12];sources=[pp*vv for pp in border for vv in generators];mons=sorted({m for pp in sources for m in pp.to_dict()});mi={m:j for j,m in enumerate(mons)};rows=[[0]*180 for _ in mons]
 for col,pp in enumerate(sources):
  for m,c in pp.to_dict().items():rows[mi[m]][col]=int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)%prime
 print('LINEAR_SYZYGY_MATRIX_READY',xyz,len(mons),180,'SECONDS',time.monotonic()-start,flush=True);NN,nullity=nmod_mat(rows,prime).nullspace();relations=[]
 for k in range(nullity):relations.append([int(NN[j,k])for j in range(180)])
 arbitrary=[(j*j+7*j+11)%prime for j in range(12)];evaluated=nmod_mat([[sum(rel[12*i+j]*arbitrary[j]for j in range(12))%prime for i in range(15)]for rel in relations],prime).rank()if relations else 0
 records.append({'parameters':xyz,'GF_prime':prime,'linear_syzygy_dimension':nullity,'arbitrary_v_coefficient_rank':evaluated,'GF_relations':relations});Path('work/2504_general_Q_linear_syzygy_probe.json').write_text(json.dumps({'scope':'GF DISCOVERY ONLY; notQQsyzygies/no deformation existence or dominance theorem','records':records},indent=2)+'\n');print('LINEAR_SYZYGY_PROBE_RESULT',xyz,'NULLITY',nullity,'COEFFICIENT_RANK',evaluated,'SECONDS',time.monotonic()-start,flush=True)
