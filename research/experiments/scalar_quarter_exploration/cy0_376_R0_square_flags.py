import json,sys
from pathlib import Path
import sympy as s
sys.path.insert(0,'code');from verify_cy_three_commutators_reduction import Y
from itertools import combinations
a,b,c,d=Y;k,p,q,r=s.symbols('k p q r');delta=s.symbols('db dc dd');coeff=s.symbols('u0:6');P=[c*c,b*d,b*c+d*d]
flags=[('b',b),('d',d),('bpd',b+d),('cpd',c+d),('generic',b+c+k*d)]
models=[];records=[]
for name,ell in flags:
 lead=next(v for v in [b,c,d]if ell.coeff(v)==1);other=[v for v in [b,c,d]if v!=lead];ch={lead:s.expand(lead-ell)}
 U=[a*a,a*ell]+[f+a*(coeff[2*j]*other[0]+coeff[2*j+1]*other[1])for j,f in enumerate(P)]
 trans=[s.expand((f.subs(dict(zip([b,c,d],[b+delta[0]*a,c+delta[1]*a,d+delta[2]*a])),simultaneous=True)-f)/a).subs(a,0).subs(ch,simultaneous=True).expand()for f in P];T=s.Matrix([[f.coeff(v)for dv in [0]for v in other]for f in trans]).reshape(6,1).jacobian(delta)
 # Pick an invertible shear minor, preferring constant ones.
 choices=[]
 for rows in combinations(range(6),3):
  det=s.factor(T[list(rows),:].det())
  if det:choices.append((bool(det.free_symbols),len(str(det)),rows,det))
 if not choices:print('RANK_FAILURE',name,T,flush=True);continue
 _,_,piv,det=min(choices);free=[j for j in range(6)if j not in piv];vals=[0]*6
 for j,v in zip(free,[p,q,r]):vals[j]=v
 out=[a*a,a*ell]+[s.expand(f+a*(vals[2*j]*other[0]+vals[2*j+1]*other[1]))for j,f in enumerate(P)]
 print('FLAG',name,'ell',ell,'SHEAR_MINOR',det,'PIVOT',piv,'NORMAL',out,flush=True)
 models.append(('R0_'+name,out,[p,q,r,k],{p:2,q:3,r:5,k:2}));records.append({'name':name,'ell':str(ell),'other':list(map(str,other)),'T':list(map(list,T.tolist())),'pivot':piv,'det':str(det),'free':free,'U':list(map(str,out))})
Path('work/376_normalizers.json').write_text(json.dumps(records,default=str,indent=2)+'\n')
src=Path('work/cy0_374_R0_c_square.py').read_text();start=src.index('for name,U,pars,sample in models:');header=src[:src.index('models=[]')];exec(header+src[start:].replace('374_','376_'))
