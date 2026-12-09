from pathlib import Path
ns={};exec(Path('work/2701_zero_GF_apolar_prefix.py').read_text(),ns);globals().update(ns)
from math import comb
for at,em in [(1,32),(1,977),(4,248),(4,761)]:
 raw=[[sample(c)for c in row]for row in R.data];primal=[[(i,j,raw[4*i+j][k])for i in range(4)for j in range(4)if raw[4*i+j][k]]for k in range(6)];mult={j:{j:1}for j in range(4)};HD=[1,4]
 for n in range(2,9):
  rows=[];ncols=4*HD[n-1]
  for prefix in range(HD[n-2]):
   for relation in primal:
    row=[0]*ncols
    for i,j,c in relation:
     for k,value in mult[4*prefix+i].items():row[4*k+j]=(row[4*k+j]+c*value)%prime
    rows.append(row)
  E,rank=nmod_mat(rows,prime).rref();pivots=[next(j for j in range(ncols)if E[k,j])for k in range(rank)];free=[j for j in range(ncols)if j not in set(pivots)];mult={j:{i:1}for i,j in enumerate(free)}
  for k,j in enumerate(pivots):mult[j]={i:(-int(E[k,c]))%prime for i,c in enumerate(free)if E[k,c]}
  HD.append(len(free));print('GF_ZERO_CURVE_DEGREE',at,em,n,len(free),'expected',comb(n+3,3),flush=True)
 print('GF_ZERO_CURVE_H',at,em,HD,flush=True)
