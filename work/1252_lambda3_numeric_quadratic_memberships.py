from pathlib import Path
from itertools import combinations_with_replacement
import sympy as s,json
from flint import nmod_mat
v=s.symbols('v:15');odd=[v[j]for j in(2,3,4,5,7,8,9,10,13)];loc={str(x):x for x in v};rec=json.loads(Path('work/1223_lambda3_filtered_Schur_derivation_report.json').read_text());Q=[s.Poly(s.sympify(p,locals=loc).subs({v[0]:1,v[1]:2,v[6]:3}),*odd,domain=s.GF(1009))for p in rec['constraints']];q=s.Poly((v[4]-2*v[5])*(v[8]-2*v[10]),*odd,domain=s.GF(1009));sources=list(Q)
for p in Q:
 for a,b in combinations_with_replacement(odd,2):sources.append(p*s.Poly(a*b,*odd,domain=s.GF(1009)))
targets=[q,q*q];mons=sorted({m for p in sources+targets for m in p.monoms()});idx={m:j for j,m in enumerate(mons)}
def row(p):
 out=[0]*len(mons)
 for m,c in p.terms():out[idx[m]]=int(c)%1009
 return out
M=nmod_mat([row(p)for p in sources],1009);E,rank=M.rref();ee=E.tolist()[:rank];piv=[next(j for j,c in enumerate(rr)if c)for rr in ee];td=[row(p)for p in targets];res=nmod_mat(td,1009)-nmod_mat([[rr[j]for j in piv]for rr in td],1009)*nmod_mat(ee,1009);result=[not any(res[j,k]for k in range(res.ncols()))for j in range(2)];print('NUMERIC_QUADRATIC_MEMBERSHIPS_J_DEGREE4',result,'SHAPE',len(sources),len(mons),'RANK',rank,flush=True);Path('work/1252_lambda3_numeric_quadratic_memberships_report.json').write_text(json.dumps({'memberships_q_qsquare':result,'shape':[len(sources),len(mons)],'rank':rank,'scope':'GF1009low1,2,3only'},indent=2)+'\n')
