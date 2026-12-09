from pathlib import Path
p=Path('work/explore573_nc_normal_quartic.py');t=p.read_text();t=t.replace('G=[];trace=[];queue=[];seen=set()','G=[];trace=[];queue=[];seen=set()\ndef wt(w):return sum(4 if a==4 else 1 for a in w)\ndef order(w):return(wt(w),-w.count(4),w)');t=t.replace('w=max(p);c=p[w]','w=max(p,key=order);c=p[w]');t=t.replace('lm=max(p);lc=p[lm]','lm=max(p,key=order);lc=p[lm]');t=t.replace("'DEGREE',len(lm)","'DEGREE',wt(lm),'LEADING',lm");t=t.replace('deg=len(la)+len(lb)-ov;key=(a,b,ov)','deg=wt(la)+wt(lb)-wt(la[-ov:]);key=(a,b,ov)');t=t.replace('if deg<=5 and la[-ov:]==lb[:ov]and key not in seen','if la[-ov:]==lb[:ov]and key not in seen')
a=t.index("q={(1,0,0,1)");b=t.index('while queue:',a)
t=t[:a]+'''slp=json.loads(Path('work/573_nc_normal_quartic.json').read_text())
for idx in[6,7]:
 p={tuple(w):K.from_sympy(s.sympify(c,locals={'u':u}))for w,c in slp['basis'][idx]['polynomial']};p,steps=normal(p)
 if p:addpoly(p,{'known_cubic':idx},steps)
q={(1,0,0,1):K.one,(0,1,1,0):-K.one,(4,):-K.one};p,steps=normal(q);addpoly(p,{'quartic_extension':1},steps)
for a in range(4):
 p,steps=normal({(4,a):K.one,(a,4):-ii});addpoly(p,{'quartic_commutation':a},steps)
completed=True
''' + t[b:]
t=t.replace('deg,a,b,ov=heapq.heappop(queue);la,lb=', 'deg,a,b,ov=heapq.heappop(queue)\n if deg>12:completed=False;break\n la,lb=')
a=t.index('results=[]');t=t[:a]+'''out={'complete':completed,'elapsed':time.monotonic()-start,'basis':trace,'leading_words':[lm for _,lm in G]};Path('work/577_weighted_basis.json').write_text(json.dumps(out,indent=2)+'\\n');print('RESULT',completed,'GB',len(G),'LEADING',[lm for _,lm in G],flush=True)
''';Path('work/explore577_weighted_basis.py').write_text(t)
