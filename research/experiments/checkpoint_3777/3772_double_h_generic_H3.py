from pathlib import Path
s=Path('work/3771_double_h_actual_pfaffians.py').read_text();s=s[:s.index("C,rec=model")];exec(compile(s,'double_h_base','exec'))
from sympy.polys.matrices import DomainMatrix as DM
C,rec=model(K.one,-K.one,T);PD=PR.to_domain();CD=DM(C,(12,12),PD);_,_,piv=CD.rref_den(method='FF');print('DOUBLE_H_GENERIC_C_RANK',len(piv),piv,flush=True);assert len(piv)==4
Z=PR.zero;O=PR.one;half=O/2;LL=[[Z]*12 for _ in range(16)];im=PR(K.from_sympy(S.I))
for col,terms in enumerate([[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-O)],[(11,half),(14,half)],[(15,O),(2,-half),(8,-half)],[(5,O),(10,O),(0,PR(xx))]]):
 for row,c in terms:LL[row][col]=c
for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):LL[4*i+j][col]=im;LL[4*j+i][col]=-im
RR=[[sum((LL[i][j]*C[j][k]for j in range(12)),Z)for k in piv]for i in range(16)];sources=[]
for k in range(4):
 for gen in range(4):
  r=[Z]*64;t=[Z]*64
  for ij in range(16):r[4*ij+gen]=RR[ij][k];t[16*gen+ij]=RR[ij][k]
  sources.extend([r,t])
HD=DM(sources,(32,64),PD);E,den,ps=HD.rref_den(method='FF');print('DOUBLE_H_GENERIC_A3',64-len(ps),'rank',len(ps),'seconds',time.monotonic()-st,flush=True)
Path('work/3772_double_h_generic_H3.json').write_text(json.dumps({'C_generic_rank':len(piv),'selected_C_columns':list(piv),'generic_A3':64-len(ps),'generic_relation_rank_degree3':len(ps),'seconds':time.monotonic()-st},indent=2)+'\n')
