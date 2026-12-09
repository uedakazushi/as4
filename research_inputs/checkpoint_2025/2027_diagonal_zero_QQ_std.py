import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_nonreduced_211_cas import replay
source=Path('certificates/scalar_quarter_Kronecker_samples_discovery/binomial_chi0_tau2.sing').read_text().replace('ring r=1009,','ring r=0,').replace('slimgb(I)','std(I)')
try:
 r=replay(source,'diagonal_zero_tau2_QQ_std','scalar_quarter_Kronecker_samples_discovery','BINOMIAL_FIXED_DISCOVERY_PASS',timeout=60,return_stdout=True);out=r.pop('stdout');r['computed_unit']='IS_UNIT' in out
 if not r['computed_unit']:r['GB']=out.split('GB_BEGIN')[1].split('GB_END')[0]
 print('D0_QQ_STD_PASS','unit',r['computed_unit'],'GBsize',len(r.get('GB','')),flush=True)
except Exception as e:r={'unresolved':type(e).__name__+':'+str(e)[-400:]};print('D0_QQ_STD_UNRESOLVED',r,flush=True)
Path('work/2027_diagonal_zero_QQ_std.json').write_text(json.dumps(r,indent=2)+'\n')
