from pathlib import Path
p=Path('work/5507_K_deformation_discriminant_A3_probe.py').read_text();body=p.split("oldF,oldK,oldCC=")[1].split("print('EXACT_SCALED_R")[0];body='oldF,oldK,oldCC='+body
body=body.replace("ks=S.Symbol('k')", "ks=S.Symbol('k')")
# The fresh permanent model supplies all preceding source variables.
head='''"""Characteristic-zero degree-four obstruction on the full K-deformation discriminant.

Only nonzero polynomial operations are inverted for the generic rank.
All original higher minors then vanish identically and specialize without
assuming the chosen generic pivots stay nonzero at closed points.
"""
from pathlib import Path
import json,time,functools,itertools,math,struct,subprocess,os,hashlib
import sympy as S
from flint import fmpq_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from exact_gaussian_univariate import GaussianUnivariateField,GaussianFraction
from first_I_K_deformation import build_K_deformation

def build_discriminant_A4_source(root,path):
 st=time.monotonic();m=build_K_deformation(root)
 F,K,CC,X,Y,T=[m[n]for n in ['F','K','CC','X','Y','T']]
'''
text=head+''.join(' '+l+'\n'for l in body.splitlines())
# Convert epsilon parity, then adapt the two fixed points and row-reduce the six original relations.
b=Path('work/5511_K_deformation_discriminant_exact_A4_Gaussian.py').read_text().split('from exact_gaussian_univariate')[1].split('G,R=GG,RR')[0]
b=b.split('GG=')[1];b='GG='+b
ad=Path('work/5515_discriminant_adapted_exact_A4.py').read_text().split('G=GG\n')[1].split("exec(Path('work/5512_")[0];ad='G=GG\n'+ad
rr=Path('work/5512_K_deformation_discriminant_normalized_exact_A4.py').read_text().split('def rref')[1].split('rows=[]')[0];rr='def rref'+rr
# Existing adapted code needs the rref helper before its final application.
b+=ad+rr
exp=Path('work/5517_discriminant_A4_polynomial_rank.py').read_text().split('# Clear all original')[1].split("print('REALIFIED")[0]
exp='# Clear all original'+exp
exp=exp.replace("path=Path('work/5517_A4_realified_source.bin')",'path=Path(path)').replace("cs=[str(int(c))for c in poly.coeffs()];txt=", "assert all(c.denominator==1 for c in poly.coeffs());cs=[str(int(c))for c in poly.coeffs()];txt=")
# Remove noisy scratch progress messages, retain exact assertions.
b=b.replace("print('FIXED_POINTS_ADAPTED_EXACT',time.monotonic()-st,flush=True)",'').replace("print('RREF_RELATIONS_READY',relp,time.monotonic()-st,flush=True)",'')
text+=''.join(' '+l+'\n'for l in (b+exp).splitlines())
text+=''' assert len(vecs)==576
 assert uu==-((k-1-G(B(S.I)))/(k-1+G(B(S.I))))**4
 return {'source_vectors':576,'real_coordinates':512,'complex_original_A4_relation_vectors':288,'bytes':path.stat().st_size,'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'seconds':time.monotonic()-st}

def verify_K_discriminant(root):
 root=Path(root);st=time.monotonic();work=root/'work'/'K_deformation_discriminant_exact';work.mkdir(exist_ok=True)
 inp=work/'source.bin';source=build_discriminant_A4_source(root,inp)
 include=Path(os.environ.get('AS4_FLINT_INCLUDE','/workspace/as4-tools/flint-deps/root/usr/include'))
 library=Path(os.environ.get('AS4_FLINT_LIBRARY','/workspace/as4-tools/flint-deps/root/usr/lib/x86_64-linux-gnu/libflint.so.19.0.0'))
 assert include.is_dir() and library.is_file(),'FLINT headers/library required; provide AS4_FLINT_INCLUDE/AS4_FLINT_LIBRARY'
 binary=work/'rank';command=[os.environ.get('CXX','g++'),'-std=c++17','-O2','-fopenmp','-I'+str(include),str(root/'code/exact_univariate_polynomial_module_rank.cpp'),str(library),'-lgmp','-Wl,-rpath,'+str(library.parent),'-o',str(binary)]
 result=subprocess.run(command,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=60);(work/'compile.txt').write_text(result.stdout);assert result.returncode==0,result.stdout
 output=work/'rank_result'
 with (work/'rank.txt').open('w')as log:result=subprocess.run([str(binary),str(inp),str(output),'600'],stdout=log,stderr=subprocess.STDOUT,timeout=660)
 assert result.returncode==0
 profile=json.loads(Path(str(output)+'_rank_profile.json').read_text())
 assert profile['pivots']==438 and profile['remaining_nonzero_source_columns']==0 and profile['remaining_source_entries']==0 and not profile['partial_pivot'],profile
 return {'status':'PASS_K_DEFORMATION_ALL_CLOSED_DISCRIMINANT_EXCLUSION_BY_EXACT_A4_DIMENSION_37','source':source,'exact_QQ_k_realified_rank':438,'exact_QQi_k_rank':219,'generic_A4_dimension':37,'all_closed_A4_dimension_at_least':37,'all_closed_non_AS_on_D_model_zero':True,'generic_pivot_units_at_closed_points_assumed':False,'finite_field_zeros_used_for_upper_rank':False,'rank_profile':profile,'rank_transcript_sha256':hashlib.sha256(Path(str(output)+'_pivots.txt').read_bytes()).hexdigest(),'full_AS4_complete':False,'seconds':time.monotonic()-st}
'''
Path('code/first_I_K_deformation_discriminant.py').write_text(text)
