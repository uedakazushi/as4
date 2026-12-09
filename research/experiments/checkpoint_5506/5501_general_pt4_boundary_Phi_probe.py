from pathlib import Path
exec(Path('work/5499_general_pt4_quadrics_remainders.py').read_text().split('common=None')[0])
common=None;records=[]
for k,(a,b)in enumerate(itertools.combinations(range(6,12),2)):
 phi=red(pf(tuple(range(6))+(a,b)).compose(*images));r=red(divmod(phi,monic)[1]);hi,ht,rr=clear_units(r)
 if not rr:continue
 common=rr if common is None else common.gcd(rr);facts=[(str(q),int(m))for q,m in rr.factor()[1]];records.append({'index':k,'H_unit_power':hi,'t_unit_power':ht,'remainder':str(rr),'factors':facts});print('PHI_REM',k,'Cdegree',rr.degrees()[0],'factor_degrees',[(tuple(map(int,q.degrees())),int(m))for q,m in rr.factor()[1]],flush=True)
print('ALL_PHI_COMMON_FACTORS',None if common is None else[(str(q),int(m))for q,m in common.factor()[1]],flush=True)
Path('work/5501_general_pt4_boundary_Phi_probe.json').write_text(json.dumps({'records':records,'common':str(common),'seconds':time.monotonic()-st},indent=2)+'\n')
