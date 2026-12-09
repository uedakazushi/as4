from pathlib import Path
import os
os.environ['BINARY_POLY_COEFFICIENT_DEGREE']='7'
src=Path('work/2351_binary_polynomial_module_discovery.py').read_text();exec(compile(src[:src.index('M=nmod_mat(')],'work/2351_exact_setup','exec'))
from flint import fmpq_mat
import gzip,hashlib
# This multiplier is a proposal from the finite-field module, checked below over QQ.
targets=[q*(gens[12]**2-2)for q in targets]
M=nmod_mat([row(dd)for dd in source_dicts],prime);E,rank=M.rref();del M;cc=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];del E;print('EXACT_MODULE_PIVOT_COLUMNS',rank,'SECONDS',time.monotonic()-start,flush=True)
lookup={mons[j]:k for k,j in enumerate(cc)}
def restricted(poly,modular=False):
 rr=[0]*rank
 for mon,c in poly.to_dict().items():
  if mon in lookup:rr[lookup[mon]]=int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)%prime if modular else c
 return rr
order=sorted(range(len(sources)),key=lambda j:len(source_dicts[j]));MM=nmod_mat([restricted(sources[j],True)for j in order],prime);ET,rank2=MM.transpose().rref();del MM;assert rank2==rank;rr=[order[next(j for j in range(ET.ncols())if ET[k,j])]for k in range(rank)];del ET;print('EXACT_MODULE_ORIGINAL_ROW_BASIS',rank,'SECONDS',time.monotonic()-start,flush=True)
QB=fmpq_mat([restricted(sources[j])for j in rr]).transpose();QT=fmpq_mat([restricted(q)for q in targets]).transpose();print('DIXON_MATRIX_READY','SECONDS',time.monotonic()-start,flush=True);solution=QB.solve(QT,algorithm='dixon');assert QB*solution==QT;del QB,QT;print('EXACT_POLYNOMIAL_MODULE_DIXON_SOLVED','SECONDS',time.monotonic()-start,flush=True)
identities=[];maxbits=0
for j,target in enumerate(targets):
 answer=ctx.constant(0);terms=[]
 for k in range(rank):
  c=solution[k,j]
  if c:
   answer+=sources[rr[k]]*c;terms.append([rr[k],str(c)]);maxbits=max(maxbits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length())
 assert answer==target,('OriginalQQpolynomialidentityfailed',j);identities.append(terms);print('FULL_ORIGINAL_PARAMETER_POLYNOMIAL_IDENTITY_PASS',j,'MAXCOEFBITS',maxbits,'SECONDS',time.monotonic()-start,flush=True)
record={'status':'PASS','scope':'EXACT originalQQ[t,v] four P*(t²-2)*pureBquadratic identities;genericnecessity,notambientfullcandidatecover','source_coefficient_parameter_degree':D,'prime_for_pivot_choice_only':prime,'source_count':len(sources),'monomials':len(mons),'selected_rank':rank,'selected_rows':rr,'selected_columns':cc,'base_source_metadata':[{'pfaffian_indices':list(ix),'top_multiplier':j,'parameter_shift':k}for n,k in labels for q,char,ix,j in [base[n]]],'target_quadrics':list(map(str,qq)),'parameter_multiplier':'t²-2','identities':identities,'max_coefficient_bits':maxbits,'source_hashes':{str(j):hashlib.sha256(str(sources[j]).encode()).hexdigest()for terms in identities for j,c in terms},'elapsed_seconds':time.monotonic()-start};raw=json.dumps(record,indent=2).encode();Path('work/2356_binary_polynomial_module_exact.json.gz').write_bytes(gzip.compress(raw,9,mtime=0));summary={k:v for k,v in record.items()if k not in ['identities','source_hashes','base_source_metadata','selected_rows','selected_columns']};Path('work/2356_binary_polynomial_module_exact_summary.json').write_text(json.dumps(summary,indent=2)+'\n');print('PASS EXACT_GENERIC_PURE_B_POLYNOMIAL_NECESSITY','COMPRESSED_BYTES',Path('work/2356_binary_polynomial_module_exact.json.gz').stat().st_size,flush=True)
