from pathlib import Path
header=Path('code/verify_scalar_quarter_zero_commutator_ten_weight_quantum_planes.py').read_text().split('minors={')[0]
t=Path('work/explore554_generic_frobenius_certificate.py').read_text();t=t[t.index('from sympy.polys.matrices import DomainMatrix'):]
t=header+'\n'+t;t=t.replace("K=s.QQ_I.frac_field(u);zero=K.zero;one=K.one", "witness=json.loads((ROOT/'research_inputs/scalar_quarter_ten_weight_generic_frobenius_pivots.json').read_text());reports=[]\nK=s.QQ_I.frac_field(u);zero=K.zero;one=K.one")
t=t.replace("Path('certificates/scalar_quarter_zero_commutator_multilinear_certificate.json')", "(ROOT/'certificates/scalar_quarter_zero_commutator_multilinear_certificate.json')")
t=t.replace("rs=M3.transpose().rref()[1];", "rs=witness['apolar3_rows'];")
t=t.replace("_,cols=G.rref();_,rsel=G.transpose().rref();", "rec=witness['relation_minors'][0];cols=rec['columns'];rsel=rec['rows'];")
t=t.replace("r4=next(j for j,row in enumerate(M4.to_list())if row[0]);", "r4=witness['apolar4_row'];")
t=t.replace("_,cols=G4.rref();_,rsel=G4.transpose().rref();", "rec=witness['relation_minors'][1];cols=rec['columns'];rsel=rec['rows'];")
t=t.replace("_,cols=G5.rref();_,rsel=G5.transpose().rref();", "rec=witness['relation_minors'][2];cols=rec['columns'];rsel=rec['rows'];")
t=t[:t.index("Path('research_inputs/scalar_quarter_ten_weight_generic_frobenius_pivots.json')")]+'''assert all(s.cancel(s.sympify(rec['minor'])-s.sympify(got['minor']))==0 for rec,got in zip(witness['relation_minors'],reports))
assert all(K.from_sympy(s.sympify(rec['minor']))!=K.zero for rec in reports)
report={'status':'PASS','scope':'The generic ten-weight candidate over Q(i)(u),and its base changes away from the recorded nonzero minors.','coefficient_field':'Q(i)(u)','quadratic_dual_dimensions':[1,4,6,4,1,0],'relation_quotient_ranks':[20,15,4],'apolar3_basis_rows':rs,'apolar3_basis_minor':str(K.to_sympy(det3)),'apolar4_basis_row':r4,'apolar4_basis_minor':str(K.to_sympy(det4)),'relation_minors':reports,'method':'Explicit quadratic relation matrices in successive apolar quotient bases;nonzero exact minors and explicit quotient maps bound both ranks.','limitations':['The recorded minor zero loci require other charts;they are not automatically nonregular points.','Quadratic Frobenius does not imply Koszul. Generic and specialized AS regularity remain unproved.']}
(ROOT/'certificates/scalar_quarter_ten_weight_generic_frobenius_certificate.json').write_text(json.dumps(report,indent=2)+'\\n');print('PASS: generic quadratic dual has dimensions14641 and nondegenerate apolar Frobenius pairings;Koszulity not asserted')
'''
Path('code/verify_scalar_quarter_ten_weight_generic_frobenius.py').write_text(t)
