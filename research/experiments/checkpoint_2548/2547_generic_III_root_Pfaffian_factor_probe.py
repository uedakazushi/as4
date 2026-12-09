"""Exact factor tests for possible sparse generic root-necessity witnesses."""
import sys,json,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();q=s.Symbol('q',real=True);x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];data=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(c for c in data['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:q,u:0,w:0})for c in row]for row in rec['polynomial_kernel']]);native=native_pfaffians(N,(q,),());ctx=native['context'];root=ctx.gens()[11]*(ctx.gens()[11]+ctx.gens()[12]*ctx.gens()[10]);linear=[];both=[]
for ix,pp in native['sources']:
 if not pp:continue
 dd=pp.to_dict()
 if not all(m[11]>0 for m in dd):continue
 linear.append(list(ix));special={}
 for mon,c in dd.items():
  mm=list(map(int,mon));e=mm[11];mm[10]+=e;mm[12]+=e;mm[11]=0;mm=tuple(mm);special[mm]=special.get(mm,0)+c*(-1 if e%2 else 1)
 if not any(special.values()):
  quotient=pp//root;assert quotient*root==pp;both.append({'indices':list(ix),'quotient':str(quotient)})
report={'scope':'Exact originalPf8 factor tests only, no candidatecover/ASclaim','v11_factor_count':len(linear),'v11_factor_indices':linear,'root_product_factor_count':len(both),'root_product_factor_quotients':both,'seconds':time.monotonic()-start};Path('work/2547_generic_III_root_Pfaffian_factor_probe.json').write_text(json.dumps(report,indent=2)+'\n');print('GENERIC_III_EXACT_ROOT_FACTOR_COUNTS',len(linear),len(both),'SECONDS',time.monotonic()-start,flush=True)
