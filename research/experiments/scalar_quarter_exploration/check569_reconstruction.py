from pathlib import Path
root=Path('/workspace/as4');old=(root/'code/verify_scalar_quarter_ten_weight_generic_frobenius.py').read_text().split("print('G3 BUILT'")[0];new=(root/'code/verify_scalar_quarter_ten_weight_all_frobenius.py').read_text().split('# Use trace coordinates')[0]
a={'__file__':str(root/'code/verify_scalar_quarter_ten_weight_generic_frobenius.py')};b={'__file__':str(root/'code/verify_scalar_quarter_ten_weight_all_frobenius.py')};exec(old,a);exec(new,b)
for key in ['M3','G3']:assert a[key]==b[key],key
assert a['EE']==b['EE'] and a['ww']==b['ww'];print('PASS: removing unused old basis inverse changes none of the reconstructed matrices or products')
