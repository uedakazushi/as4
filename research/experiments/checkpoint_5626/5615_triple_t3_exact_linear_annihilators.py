from pathlib import Path
exec(Path('work/5613_triple_cubic_P_linear_annihilator_probe.py').read_text().split('A=nmod_mat')[0])
from flint import fmpq_mat
A=nmod_mat([ev(q)for q in sources],p);RR,r=A.rref();monrows=[next(j for j in range(RR.ncols())if RR[i,j])for i in range(r)];SS,rt=A.transpose().rref();sourcecols=[next(j for j in range(SS.ncols())if SS[i,j])for i in range(rt)];assert rt==r==1122
print('FIXED_GF_SELECTED_SQUARE',r,time.monotonic()-st,flush=True)
def vec(q):
 row={}
 for ex,c in q.to_dict().items():row[wh[ex[:12]]]=row.get(wh[ex[:12]],fmpq(0))+c*at**int(ex[12])
 return row
src=[vec(sources[j])for j in sourcecols];dst=[vec(q)for q in targets];Afull=fmpq_mat(len(mons),r);Bfull=fmpq_mat(len(mons),12)
for j,row in enumerate(src):
 for i,c in row.items():Afull[i,j]=c
for j,row in enumerate(dst):
 for i,c in row.items():Bfull[i,j]=c
AA=fmpq_mat([[Afull[i,j]for j in range(r)]for i in monrows]);BB=fmpq_mat([[Bfull[i,j]for j in range(12)]for i in monrows]);print('EXACT_DIXON_SOLVE_START',time.monotonic()-st,flush=True);X=AA.solve(BB,algorithm='dixon');assert AA*X==BB;print('EXACT_DIXON_SOLVE_DONE',time.monotonic()-st,flush=True)
E=Bfull-Afull*X;R,rank=E.rref();piv=[next(j for j in range(12)if R[i,j])for i in range(rank)];free=[j for j in range(12)if j not in piv];K=fmpq_mat(12,len(free))
for j,k in enumerate(free):
 K[k,j]=1
 for i,pv in enumerate(piv):K[pv,j]=-R[i,k]
assert E*K==fmpq_mat(len(mons),len(free));coeff=X*K;assert Afull*coeff==Bfull*K
L,rankL=K.transpose().rref();forms=[[L[i,j]for j in range(12)]for i in range(rankL)];print('EXACT_P_LINEAR_ANNIHILATORS',rankL,[[str(c)for c in row]for row in forms],time.monotonic()-st,flush=True)
# Repeat with RREF forms so the stored witness certifies these literal forms.
LL=fmpq_mat(forms).transpose();coeff=X*LL;assert Afull*coeff==Bfull*LL
report={'status':'PASS_EXACT_QQ_FULL_ALL1360_ROWS_SIX_P_LINEAR_ANNIHILATORS_AT_TRIPLE_T3','point':[3,3,3],'prime_used_only_for_selection':p,'selected_source_columns':sourcecols,'selected_monomial_rows':monrows,'rank':r,'all_monomial_rows':len(mons),'linear_annihilators':[[str(c)for c in row]for row in forms],'coefficient_matrix':[[str(coeff[i,j])for j in range(rankL)]for i in range(r)],'seconds':time.monotonic()-st};Path('work/5615_triple_t3_exact_linear_annihilators.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS_ALLROWS_EXACT_FIXED_TRIPLE_LINEAR_MEMBERSHIP',time.monotonic()-st,flush=True)
