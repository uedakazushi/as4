"""Finite-field discovery only, from the original descended relation image."""
import sys,runpy,json,time,itertools,hashlib,os
from pathlib import Path
sys.path.insert(0,'code')
from flint import nmod_mat,nmod_mpoly_ctx
ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False})
B,H,F=ns['B'],ns['H'],ns['F'];p,em,mm,rm=1000000181,986098705,708526537,296491852;start=time.monotonic();imod=int(ns['s'].sqrt_mod(-1,p,all_roots=True)[0])
def sb(c):
 def ev(poly):return sum(int(a.numerator)*pow(int(a.denominator),-1,p)*pow(3,int(m[0]),p)for m,a in poly.to_dict().items())%p
 den=ev(c.den);assert den;return(ev(c.real)+imod*ev(c.imag))*pow(den,-1,p)%p
def sh(c):return(sb(c.a)+em*sb(c.b))%p
def sf(c):return(sh(c.a)+rm*sh(c.b))%p
assert em*em%p==sb(H.square)and rm*rm%p==sh(F.square)
W=[[sf(ns['descended'][16*i+j])for j in range(16)]for i in range(16)]
E,rank=nmod_mat(W,p).rref();assert rank==6;cols=[next(j for j in range(16)if E[k,j])for k in range(6)];R=[[row[j]for j in cols]for row in W]
cx=nmod_mpoly_ctx.get(('x','y','z'),p,ordering='lex');x,y,z=cx.gens();point=[cx.constant(1),x,y,z]
M=[[sum((point[l]*R[4*i+l][j]for l in range(4)),cx.constant(0))for j in range(6)]for i in range(4)]
minors=[]
for cc in itertools.combinations(range(6),4):
 out=cx.constant(0)
 for perm in itertools.permutations(range(4)):
  term=cx.constant(((-1)**sum(perm[i]>perm[j]for i in range(4)for j in range(i+1,4)))%p)
  for i,j in enumerate(perm):term*=M[i][cc[j]]
  out+=term
 minors.append(out)
script='ring R='+str(p)+',(x,y,z),lp;\nshort=0;option(redSB);\nideal I='+','.join(map(str,minors))+';\nideal G=std(I);\nprint("POINT_CHART_GROEBNER");G;\nprint("POINT_CHART_VDIM");vdim(G);\nideal Z=eliminate(G,x*y);\nprint("RHO_LITERAL_BEGIN");print(Z[1]);print("RHO_LITERAL_END");\nprint("GENERIC_BINARY_POINT_GF_DISCOVERY_ONLY_PASS");\nquit;\n'
Path('work/2385_binary_generic_point_annihilators.sing').write_text(script)
from scalar_quarter_nonreduced_211_cas import replay
os.environ['AS4_SINGULAR']='/tmp/as4-cas-clean/root/usr/bin/Singular'
rec=replay(script,'generic_binary_t3_point_chart',subdir='binary_generic_point_discovery',marker='GENERIC_BINARY_POINT_GF_DISCOVERY_ONLY_PASS',timeout=45,return_stdout=True)
literal=rec['stdout'].split('RHO_LITERAL_BEGIN\n')[1].split('\nRHO_LITERAL_END')[0];sym=ns['s'];zz=sym.Symbol('z');poly=sym.Poly(sym.sympify(literal.replace('^','**')),zz,modulus=p)
from flint import nmod_poly
factor=nmod_poly([int(poly.nth(j))%p for j in range(poly.degree()+1)],p).factor();factors=[{'coefficients':[int(c)for c in q.coeffs()],'exponent':e}for q,e in factor[1]]
rec.update({'scope':'GF DISCOVERY ONLY, no characteristiczero point or regularity theorem','prime':p,'embedding':[em,mm,rm],'original_relation_image_columns':cols,'W_sha256':hashlib.sha256(json.dumps(W).encode()).hexdigest(),'relation_image':R,'rho_factors':factors,'elapsed_seconds':time.monotonic()-start})
Path('work/2385_binary_generic_point_annihilators.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec['stdout'],flush=True);print('GF_ONLY_RHO_FACTORS',factors,flush=True)
