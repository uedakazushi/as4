from pathlib import Path
src=Path('work/cy0_248_Fzero_C3_required_Q.py').read_text();src=src[:src.index('es=[]')];exec(compile(src,'required_Q_prefix','exec'))
shared=[nn[0][0],nn[0][1],nn[1][0],nn[1][2],nn[2][1],nn[2][2],qreq[0][1],qreq[0][2],qreq[1][2]];images=[]
for i,a in enumerate(shared):
 ex=s.sympify(str(a.n),locals=ld);images.append(ex);print('SHARED',i,[(f if s.count_ops(f)<100 else str(s.count_ops(f))+'ops',k) for f,k in s.factor_list(ex)[1]],flush=True)
cy=[qreq[0][1]-qreq[1][0],qreq[0][2]+qreq[2][0],qreq[1][2]-qreq[2][1]];es=[core(s.sympify(str(e.n),locals=ld),units+images) for e in cy]
for i,e in enumerate(es):print('CY_CORE',i,s.factor(e),flush=True)
pickle.dump((units,images,es),open('work/cy0_248_Fzero_C3_support.pkl','wb'));GB=s.groebner(es,g,lam,order='grevlex');print('CY_SUPPORT_GB',list(GB),flush=True);pickle.dump(list(GB),open('work/cy0_248_Fzero_C3_support_gb.pkl','wb'))
