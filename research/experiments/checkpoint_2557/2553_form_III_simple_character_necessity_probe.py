"""Exact SS factor diagnostic and GF discovery of simple character necessities."""
import sys,json,gzip,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as sy
from flint import fmpq,nmod_mat
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();rec=json.loads(gzip.decompress(Path('work/2549_form_III_J_character_kernel.json.gz').read_bytes()));pd=json.loads(Path('work/2552_form_III_root_character_membership.json').read_text());z=sy.Symbol('z',real=True);N=sy.Matrix([[sy.sympify(c,locals={'z':z})for c in row]for row in rec['polynomial_kernel']]);native=native_pfaffians(N,(z,),());ctx=native['context'];weights=rec['kernel_characters'];fw=rec['frame_characters'];v=sy.symbols('v:12');p=[sy.sympify(c,locals={'z':z})for c in pd['family_character_point']];assert p[2]==p[8]==z**-2;P=native['SS'];restricted={m:c for m,c in P.to_dict().items()if m[2]==0 and m[9]==0};print('EXACT_SS_P_ON_V2_V9_ZERO',str(ctx.from_dict(restricted)),flush=True)
exprs=[v[9]**2];labels=['v9square'];target_parity=[0]
for j in range(12):
 if j in [2,8]:continue
 anchor=2 if weights[j]==0 else 8
 L=sy.cancel(v[j]-z*z*p[j]*v[anchor])
 for mult in [2,8]:exprs.append(v[mult]*L);labels.append('v'+str(mult)+'_L'+str(j));target_parity.append((weights[mult]+weights[j])%2)
exprs +=[v[2]**2+v[8]**2-2*v[8]*v[11],v[2]*(v[11]-v[8])];labels+=['root_even','root_odd'];target_parity +=[0,1]

def primitive(expr):
 num,den=sy.cancel(expr).as_numer_denom();assert not set(den.free_symbols)-{z};poly=sy.Poly(num,*v,z,domain=sy.QQ);return ctx.from_dict({m:fmpq(int(c.p),int(c.q))for m,c in poly.terms()})
quads=list(map(primitive,exprs));targets=[P*qq for qq in quads];prime=1000000007;at=2

def evaluate(pp):
 out={}
 for mon,c in pp.to_dict().items():
  m=tuple(map(int,mon[:12]));co=int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(at,int(mon[-1]),prime)%prime;out[m]=(out.get(m,0)+co)%prime
 return{m:co for m,co in out.items()if co}
pfgf=[(sum(fw[j]for j in ix)%2,evaluate(pp))for ix,pp in native['sources']];tt=list(map(evaluate,targets));assert all(evaluate(qq)for qq in quads);membership=[False]*len(targets);ranks={}
for char in [0,1]:
 ids=[j for j,c in enumerate(target_parity)if c==char];ss=[]
 for pfchar,poly in pfgf:
  for j in range(12):
   if(pfchar+weights[j])%2!=char:continue
   pp={}
   for m,c in poly.items():mm=list(m);mm[j]+=1;pp[tuple(mm)]=c
   ss.append(pp)
 ts=[tt[j]for j in ids];mons=sorted({m for poly in ss+ts for m in poly});lookup={m:j for j,m in enumerate(mons)}
 def row(poly):
  out=[0]*len(mons)
  for m,c in poly.items():out[lookup[m]]=c
  return out
 print('GF_SIMPLE_CHARACTER_MATRIX',char,len(ss),len(mons),'SECONDS',time.monotonic()-start,flush=True);E,rank=nmod_mat([row(poly)for poly in ss],prime).rref();piv=[next(j for j in range(E.ncols())if E[i,j])for i in range(rank)];TT=[row(poly)for poly in ts];coeff=nmod_mat([[rr[j]for j in piv]+[0]*(E.nrows()-rank)for rr in TT],prime);rem=nmod_mat(TT,prime)-coeff*E
 for i,j in enumerate(ids):membership[j]=not any(int(rem[i,k])for k in range(rem.ncols()))
 ranks[str(char)]=rank
report={'scope':'Exact originalSSrestriction and GFONLY simplePquadraticmembership; no genericnecessity/coverageclaim','P_v2_v9_zero_is_zero':not bool(restricted),'P_v2_v9_zero':str(ctx.from_dict(restricted)),'labels':labels,'target_quadrics':list(map(str,quads)),'target_parities':target_parity,'GF_target_membership':membership,'GF_ranks':ranks,'seconds':time.monotonic()-start};Path('work/2553_form_III_simple_character_necessity_probe.json').write_text(json.dumps(report,indent=2)+'\n');print('GF_SIMPLE_III_NECESSITY_RESULTS',list(zip(labels,membership)),'SECONDS',time.monotonic()-start,flush=True)
