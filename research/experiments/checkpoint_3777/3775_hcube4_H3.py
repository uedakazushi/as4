from pathlib import Path
s=Path('work/3774_hcube4_split_f_filtration.py').read_text()
# Replace the actual analysis call in the constructed model with a direct exact cubic rank check.
s=s.replace("exec(compile(b,'h4_actual_split_f_closed_model','exec'))", """b=b.replace('analyze_model(kind,F,V,C,K)','closed_h3_model(kind,F,V,C,K)')
exec(compile(b,'h4_actual_split_f_closed_model','exec'))""")
def closed_h3_model(kind,F,V,C,K):
 from sympy.polys.matrices import DomainMatrix as DM
 import itertools,time
 Z,O=K.zero,K.one;half=O/K.convert(2);LL=[[Z]*12 for _ in range(16)];im=K.from_sympy(S.I);xx=K.one/K.from_sympy(S.real_root(4,3))-K.from_sympy(S.real_root(4,3))**2
 for col,terms in enumerate([[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-O)],[(11,half),(14,half)],[(15,O),(2,-half),(8,-half)],[(5,O),(10,O),(0,xx)]]):
  for row,c in terms:LL[row][col]=c
 for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):LL[4*i+j][col]=im;LL[4*j+i][col]=-im
 assert all(not c.b for row in C for c in row);CC=[[c.a for c in row]for row in C];RR=[[sum((LL[i][j]*CC[j][k]for j in range(12)),Z)for k in range(6)]for i in range(16)];src=[]
 for k in range(6):
  for gen in range(4):
   r=[Z]*64;t=[Z]*64
   for ij in range(16):r[4*ij+gen]=RR[ij][k];t[16*gen+ij]=RR[ij][k]
   src.extend([r,t])
 rank=DM(src,(48,64),K).rank();print('HCUBE4_EXACT_A3',64-rank,flush=True)
Path('work/3775_hcube4_H3_result.txt').write_text('Pending\n')
exec(compile(s,'h4_H3','exec'))
