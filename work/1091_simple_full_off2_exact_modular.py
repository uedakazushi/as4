import sys,json;sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_modular_cas import replay_modular
folder=Path('work/1091_simple_full_off2_exact_modular');folder.mkdir(exist_ok=True);target=folder/'off2_basis.txt';target.unlink(missing_ok=True)
source=Path('work/1086_simple_full_torus_scan/simple3_flag_full_off2.sing').read_text();prefix=source.split('ideal G=slimgb(J);')[0].replace('ring r=1009','LIB "modstd.lib";ring r=0')
script=prefix+'ideal G=modGB("slimgb",J,1);if(reduce(poly(1),G)!=1){ERROR("Proper");}ideal RED=reduce(J,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Original");}}print("DIM");dim(G);print("SIZE");ncols(G);write("'+str(target.resolve())+'",string(G));print("SIMPLE_FULL_OFF2_MODULAR_PASS");quit;'
report=replay_modular(script,'off2_WIP',subdir='finite_three_simple_full_WIP',marker='SIMPLE_FULL_OFF2_MODULAR_PASS',timeout=180);(folder/'report.json').write_text(json.dumps(report,indent=2)+'\n');print('EXACT_BASIS_GENERATED',target.stat().st_size,flush=True)
