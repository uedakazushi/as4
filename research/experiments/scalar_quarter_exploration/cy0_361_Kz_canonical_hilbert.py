import json,sympy as s,sys
sys.path.insert(0,'code')
from verify_x_full22 import exact_hilbert_from_coefficients
r=json.load(open('work/361_Kz_canonical.json'));R=s.Matrix(r['canonical_relations_abef']);K=s.QQ_I;rels=[[(j//4,j%4,K.from_sympy(co))for j,co in enumerate(row)if co]for row in R.tolist()]
dim,report=exact_hilbert_from_coefficients(rels,K,9);print('EXACT_HILBERT',dim);json.dump({'dimensions':dim,'report':report},open('work/361_Kz_canonical_hilbert.json','w'),indent=2)
