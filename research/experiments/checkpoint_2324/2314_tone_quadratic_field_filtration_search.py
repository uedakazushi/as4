import runpy,time,json
from pathlib import Path
ns=runpy.run_path('work/2313_tone_quadratic_point_annihilators.py');globals().update(ns)
start_time=time.monotonic()
points=[[F.zero,F.one,F(K.from_sympy((-1+s.I*s.sqrt(3))/2)),F.zero],[F.zero,F.one,F(K.from_sympy((-1-s.I*s.sqrt(3))/2)),F.zero]]+allpoints

def spacekey(rows):return tuple(tuple((co.a,co.b)for co in row)for row in rows)
spaces=[[]];lookup={():0};queue=[0]
while queue:
 j=queue.pop(0)
 for pp in points:
  SS=rbF(spaces[j]+[pp],4);kk=spacekey(SS)
  if kk not in lookup:lookup[kk]=len(spaces);spaces.append(SS);queue.append(len(spaces)-1)
print('QUADRATIC_POINT_FLATS',len(spaces),flush=True)
ideals={j:ideal(SS)for j,SS in enumerate(spaces)};ann={j:{n:null(ideals[j][n],dims[n])for n in range(5)}for j in range(len(spaces))};mults={(n,p):multiply(n,pp)for p,pp in enumerate(points)for n in range(4)};edges={j:[]for j in range(1,len(spaces))};missing=[]
for J,SS in enumerate(spaces):
 for p,pp in enumerate(points):
  SI=rbF(SS+[pp],4)
  if len(SI)!=len(SS)+1:continue
  I=lookup[spacekey(SI)];eqs=[];colons=[]
  for n in range(4):
   AA=ann[J][n+1];eq=mulM(mults[n,p],transpose(AA,dims[n+1]),len(AA));eqs.append(eq);colons.append(rbF(null(transpose(eq,len(AA)),dims[n]),dims[n]))
  target=lookup.get(spacekey(colons[1]))
  if target is None:
   missing.append({'I':I,'J':J,'point':p,'target':colons[1]});continue
  valid=True
  for n in range(4):
   if len(ideals[target][n])!=len(colons[n]):valid=False;break
   cols=len(eqs[n][0])if eqs[n]else 0
   if any(co for row in mulM(ideals[target][n],eqs[n],cols)for co in row):valid=False;break
  if valid and len(ideals[target][4])==1:edges[I].append((J,p,target))
 if J%10==0:print('QUADRATIC_FLAT_PROCESSED',J,flush=True)
allowed=set(range(len(spaces)))
while True:
 bad={j for j in allowed if j and not any(a in allowed and c in allowed for a,b,c in edges.get(j,[]))}
 if not bad:break
 allowed-=bad
full=lookup[spacekey(rbF([[F(int(i==j))for j in range(4)]for i in range(4)],4))];found=full in allowed
print('QUADRATIC_FLAT_RESULT','ALLOWED',len(allowed),'FULL',found,'MISSING',len(missing),flush=True)
witness={'found':found,'field_D':[str(c)for c in D.to_list()],'space_count':len(spaces),'allowed':sorted(allowed),'missing_count':len(missing)}
if found:
 table={};todo=[full]
 while todo:
  j=todo.pop()
  if j==0 or j in table:continue
  choices=[edge for edge in edges[j]if edge[0]in allowed and edge[2]in allowed];edge=min(choices,key=lambda ee:(len(spaces[ee[0]])+len(spaces[ee[2]]),ee));table[j]=edge;todo.extend((edge[0],edge[2]))
 used={0}|set(table)|{ee[0]for ee in table.values()}|{ee[2]for ee in table.values()};witness.update(filtration=table,full=full,points=[[encode(co)for co in row]for row in points],subspaces={j:[[encode(co)for co in row]for row in spaces[j]]for j in used});print('QUADRATIC_FIELD_KOSZUL_FILTRATION_FOUND',len(table),flush=True)
Path('work/2314_tone_quadratic_field_filtration_search.json').write_text(json.dumps(witness,indent=2)+'\n')
