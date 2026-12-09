import sys
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_cas import replay
s=Path('work/924_double3_lambda010.sing').read_text().split('ideal G=')[0]
s+='ideal G=slimgb(J);if(reduce(poly(1),G)!=1){ERROR("Nonunit control");}ideal T=v8^2,(4*v1-v11)^2;ideal RED=reduce(T,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Necessary radical target");}}ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Original");}}print("DOUBLE010_RADICAL_NECESSITY_PASS");quit;\n'
print(replay(s,'global_radical_necessities',subdir='finite_three_double_lambda010_elimination',marker='DOUBLE010_RADICAL_NECESSITY_PASS',timeout=60))
