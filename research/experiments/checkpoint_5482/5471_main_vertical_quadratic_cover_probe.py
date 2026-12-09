from pathlib import Path
p=Path('work/5470_main_vertical_local_unit_covers.py').read_text()
p=p.replace('from finite_split_fiber_product import Product','import sys;sys.path.insert(0,"work")\nfrom work_dummy import unused'if False else'import sys;sys.path.insert(0,"work")\nfrom 5471_quadratic_residue_product import Product')
# Python module identifiers cannot begin with digits; load the dedicated local module explicitly.
p=p.replace('from 5471_quadratic_residue_product import Product','import importlib.util\n_spec=importlib.util.spec_from_file_location("quadratic_residue_product", "work/5471_quadratic_residue_product.py");_qr=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(_qr);Product=_qr.Product;QuadFinite=_qr.QuadFinite;certify=_qr.quadratic_pivot_certificate()')
p=p.replace("for case in cases:\n", "for case in cases:\n if case['case_index']not in[8,9,41,51]:continue\n")
p=p.replace('def ev(v,e):','base=QuadFinite(p,next(d for d in range(2,p)if pow(d,(p-1)//2,p)==p-1))\n    def ev(v,e):')
p=p.replace("return(polmod(v.real,e[0])+e[1]*polmod(v.imag,e[0]))*pow(polmod(v.den,e[0]),-1,p)%p", "return base((polmod(v.real,e[0])+e[1]*polmod(v.imag,e[0]))*pow(polmod(v.den,e[0]),-1,p)%p)")
p=p.replace("return(ev(v.a,e[:-1])+e[-1]*ev(v.b,e[:-1]))%p","return ev(v.a,e[:-1])+e[-1]*ev(v.b,e[:-1])")
a="qs=list(map(int,sp.sqrt_mod(ev(Q.square,[ur,im]),p,all_roots=True)))\n      if len(qs)!=2 or not all(qs):raise ValueError('not_etale_split')"
b="val=ev(Q.square,[ur,im]);assert not val.b and val.a\n      rr=sp.sqrt_mod(val.a,p,all_roots=True)\n      if rr:qs=[base(int(vv))for vv in rr]\n      else:\n       rr=sp.sqrt_mod(val.a*pow(base.delta,-1,p)%p,p,all_roots=True);assert len(rr)==2;qs=[base.pair(0,int(vv))for vv in rr]"
assert a in p;p=p.replace(a,b).replace('field=Product(p,n)','field=Product(base,n)')
p=p.replace("'embeddings':embeddings","'quadratic_nonsquare':base.delta,'embeddings':[[ur,im,[v.a,v.b]]for ur,im,v in embeddings]")
p=p.replace('5470_main_vertical_local_unit_covers.json','5471_main_vertical_quadratic_covers.json')
Path('work/5471_main_vertical_quadratic_covers.py').write_text(p)
