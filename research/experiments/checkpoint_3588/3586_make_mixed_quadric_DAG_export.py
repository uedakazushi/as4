from pathlib import Path
s=Path('work/3581_export_necessary_quadric_closure.py').read_text().replace("'work/3576_necessary_quadric_pool.json'","'work/3583_reflected_fourteen_pool.json'").replace("'work/3581_fourteen_quadric_closure_targets.bin'","'work/3586_fifteen_mixed_closure_targets.bin'").replace("'work/3581_closure_export_report.json'","'work/3586_mixed_closure_export_report.json'")
s=s.replace("out.write(struct.pack('<IIII',magic,p,len(quads)*len(cubics),nt))","out.write(struct.pack('<IIII',magic,p,ns+len(quads)*len(cubics),nt));out.write(mm[16:pos])")
s=s.replace("'sources':len(quads)*364","'sources':5940+len(quads)*364")
exec(compile(s,'mixed15export','exec'))
