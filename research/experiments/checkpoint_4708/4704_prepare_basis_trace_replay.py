from pathlib import Path
import inspect,json,datetime,os,signal
import sys
sys.path.insert(0,'code')
import apolar_native_quadratic_filtration as original
pid=174583
try:
 cmd=Path('/proc/'+str(pid)+'/cmdline').read_bytes();assert b'4700_generic_diagonal_reverse_filtration.py' in cmd;os.kill(pid,signal.SIGTERM)
except FileNotFoundError:pass
Path('work/4704_reverse_replaced_by_local_minor_method.json').write_text(json.dumps({'status':'INTENTIONALLY_STOPPED_PARTIAL_REVERSE_FILTRATION_NOT_MATHEMATICAL_FAILURE','pid':pid,'reason':'After 8+ minutes h1 still incomplete; all high-degree exclusions are matrix-minor-only. Replace slow alternative global basis by complete generic basis-rank trace and finite local norm-unit minor covers. Existing lex generic branches remain fully PASS.','time':datetime.datetime.now(datetime.timezone.utc).isoformat()},indent=2)+'\n')
s=inspect.getsource(original)
a='    norms=[]\n';b='    norms=[];basis_trace=[]\n';assert s.count(a)==1;s=s.replace(a,b)
a='        def result(B,cols,rows):\n';b=a+'            basis_trace.append([M.rows,M.cols,B.rows])\n';assert s.count(a)==1;s=s.replace(a,b)
a="'pivot_norms':norms,";assert s.count(a)==1;s=s.replace(a,"'basis_trace':basis_trace,"+a)
Path('work/4704_apolar_basis_trace.py').write_text(s)
s=Path('work/4694_generic_diagonal_projective_filtration.py').read_text().replace('from apolar_native_quadratic_filtration import certify',"certify=runpy.run_path('work/4704_apolar_basis_trace.py',run_name='basis_trace')['certify']").replace('4694_generic_diagonal_projective_filtration.json','4704_generic_diagonal_basis_trace_filtration.json');Path('work/4704_generic_diagonal_basis_trace_filtration.py').write_text(s)
