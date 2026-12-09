from pathlib import Path
ns={};exec(Path('work/2149_double_other_main_candidates.py').read_text().split('H,_=hilbert')[0],ns);R=ns['R'];K=ns['K'];DM=ns['DM'];itertools=ns['itertools'];s=ns['s'];zero=K.zero;one=K.one
E,piv=R.transpose().rref();free2=[j for j in range(16) if j not in piv];rows=[]
for rr in R.transpose().to_list():
 for j in range(4):
  for side in [0,1]:
   row=[zero]*64
   for word,co in enumerate(rr):
    i,k=divmod(word,4);ix=16*j+4*i+k if side==0 else 16*i+4*k+j;row[ix]+=co
   rows.append(row)
E3,piv3=DM(rows,(48,64),K).rref();free3=[j for j in range(64) if j not in piv3];Q=[[zero]*20 for j in range(64)]
for k,j in enumerate(free3):Q[j][k]=one
for k,j in enumerate(piv3):
 for l,c in enumerate(free3):Q[j][l]=-E3[k,c].element
out=[]
for lam in [one,-one]:
 equations=[]
 for j in range(4):
  for l in range(20):equations.append([Q[4*word+j][l]-lam*Q[16*j+word][l] for word in free2])
 N=DM(equations,(80,10),K).nullspace();forms=[]
 for co in N.to_list():forms.append([(str(ns['Y'][word//4])+str(ns['Y'][word%4]),str(K.to_sympy(x))) for word,x in zip(free2,co) if x])
 print('NORMAL_QUADRICS',str(K.to_sympy(lam)),N.shape[0],forms,flush=True);out.append({'lambda':str(K.to_sympy(lam)),'dimension':N.shape[0],'forms':forms})
Path('work/2152_main10_normal_quadrics.json').write_text(__import__('json').dumps(out,indent=2)+'\n')
