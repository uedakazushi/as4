from pathlib import Path
ns={};exec(Path('work/2107_squared_residual_squares.py').read_text().split('reports=[]')[0],ns);D=ns['D'];s=ns['s'];u=ns['u'];ctx=D['context'];v=ctx.gens();P=D['SS'];print('P_FACTOR',s.factor(s.sympify(str(P))),flush=True);import itertools,json
rows=[]
for n in [2,4,6]:
 for ix in itertools.combinations(range(12),n):
  pp=D['pfaffian'](ix)
  if pp:
   dd=pp.to_dict();mons={mon[:12] for mon in dd};alone=all(not any(mon[j] for j in range(12) if j!=1) for mon in dd)
   if alone:print('UNIT_MINOR',n,ix,str(pp),flush=True)
   rows.append((len(dd),n,ix,str(pp)))
rows.sort();print('SIMPLEST',rows[:35],flush=True);Path('work/2109_squared_residual_minor_scan.json').write_text(json.dumps(rows[:100],indent=2)+'\n')
