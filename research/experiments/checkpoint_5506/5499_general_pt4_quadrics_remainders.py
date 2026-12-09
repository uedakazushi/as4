from pathlib import Path
exec(Path('work/5498_general_constructed_pt4_boundary_P.py').read_text().rsplit("report={'status'",1)[0])
monic=red(-I*QQ[1]/8);assert monic.degrees()[0]==2
rem=[]
for k,q in enumerate(QQ):
 rr=red(divmod(q,monic)[1]);assert all(ex[0]==0 for ex in rr.monoms());rem.append(rr)
def clear_units(q):
 if not q:return 0,0,q
 hi=max(int(ex[1])for ex in q.monoms());ht=max(int(ex[2])for ex in q.monoms());p=z
 for ex,co in q.to_dict().items():p+=co*C**int(ex[0])*H**int(ex[3]+hi-ex[1])*y**int(ex[4])*t**int(ex[5]+ht-ex[2])
 assert not red(p-q*H**hi*t**ht);return hi,ht,p
common=None
for k,r in enumerate(rem):
 if not r:continue
 hi,ht,p=clear_units(r);common=p if common is None else common.gcd(p);print('REMAINDER',k,'units',hi,ht,'factors',[(str(f),int(m))for f,m in p.factor()[1]],flush=True)
print('PARAMETER_GCD',None if common is None else[(str(f),int(m))for f,m in common.factor()[1]],flush=True)
Path('work/5499_general_pt4_quadrics_remainders.json').write_text(json.dumps({'monic_C_quadric':str(monic),'remainders':list(map(str,rem)),'parameter_gcd':str(common),'seconds':time.monotonic()-st},indent=2)+'\n')
