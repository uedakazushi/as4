from pathlib import Path
import sys,itertools,time,json,sympy as S
from flint import nmod_mat
start=time.monotonic();CTX={}
def capture_h4(ctx):CTX.update(ctx)
s=Path('work/3782_hcube4_choose_point_filtration.py').read_text()
needle="assert needle in base;base=base.replace(needle,insert+needle);"
assert needle in s
extra="extra=\"start=s.index(' cycle=[psi]');s=s[:start]+\\\" capture_h4(locals());return\\\\n\\\"\\n\"\n"
s=s.replace(needle,extra+"assert needle in base;base=base.replace(needle,insert+extra+needle);")
POINT_INDEX=2;oldargv=sys.argv;sys.argv=['h4_capture','2'];exec(compile(s,'capture_h4_selected_point','exec'));sys.argv=oldargv
assert CTX
Q,prime=CTX['Q'],CTX['prime'];sample=CTX['sample'];lq=CTX['lq'];lift=CTX['lift'];K=globals()['K'];points_exact=[[lq(c)for c in CTX['up']],[lq(c)for c in CTX['um']]];gb=CTX['gb'];bq,cq=CTX.get('bq'),CTX.get('cq');c0=CTX['c0'];rho=CTX['rho'];BP=CTX['BP'];vb=CTX['vb']
for j,(cc0,mult)in enumerate(CTX['candidates']):
 gg=BP.zero
 for pp in CTX['orig']:
  pol=BP.zero
  for m,c in pp.to_dict().items():pol+=BP(c*cc0**m[1])*vb**m[0]
  if pol:gg=pol if not gg else gg.gcd(pol)
 gg=gg.monic()
 if gg.degree()==1:
  bb=-gg.to_dict().get((0,),K.zero);points_exact.append([Q.one,lq(lift(bb)),lq(lift(cc0)),lq(rho)])
 else:
  assert gg.degree()==2 and cc0==c0
  for sign in[1,-1]:points_exact.append([Q.one,(-lq(bq)+sign*Q.generator)/2,lq(lift(cc0)),lq(rho)])
points_exact += [[Q(int(i==j))for j in range(4)]for i in range(4)]
points_exact=[CTX['normalize'](p)for p in points_exact];assert all(p is not None for p in points_exact)
LL,C=CTX['LL'],globals()['C'];F=CTX['F'];Z=F.zero
FC=[[sum((LL[i][j]*C[j][k]for j in range(12)),Z)for k in range(12)]for i in range(16)];WW=[[sum((FC[i][k]*LL[j][k]for k in range(12)),Z)for j in range(16)]for i in range(16)];exact_w=[lq(c)for row in WW for c in row];ww=list(map(sample,exact_w))
for j,p in enumerate(points_exact):
 MM=[[sum((CTX['RQ'][4*i+k][q]*p[k]for k in range(4)),Q.zero)for q in range(6)]for i in range(4)];_,rr=nmod_mat([[sample(c)for c in row]for row in MM],prime).rref();print('H4_POINT_MOD_RANK',j,rr,flush=True)
source=Path('work/2734_half_GF_filtration_search.py').read_text();source=source[source.index('dims=[1,4,6,4,1]'):source.index('report=')]
source=source.replace("symbolic_points=[[0,0,1,0],[0,1,-1,0]]+cycle_data['modular_points'];points=[[int(c)%prime for c in row]for row in symbolic_points]","symbolic_points=points_exact;points=[[sample(c)for c in row]for row in symbolic_points]")
source=source.replace('for size in range(1,len(points)+1):','for size in range(1,5):')
source=source.replace('range(8):','range(4):').replace('len(nodes)>5000','len(nodes)>2000');exec(compile(source,'h4_GF_discovery','exec'))
Path('work/3788_hcube4_GF_filtration_standard.json').write_text(json.dumps({'status':'GF_DISCOVERY_ONLY_NOT_AS_PROOF','prime':prime,'nodes':nodes,'edges':edges,'filtration':result,'point_count':len(points_exact),'seconds':time.monotonic()-start},indent=2)+'\n')
