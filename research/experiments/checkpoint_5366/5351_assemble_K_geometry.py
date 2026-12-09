from pathlib import Path
base=Path('work/5344_Szero_K_generic_tensors.py').read_text();base=base[:base.index("if __name__=='__main__':")];base=base.replace("sys.path.insert(0,'code')\n",'').replace('from first_I_resonant_fzero_uniform_Koszul import echelon,null,point_quadratic','from first_I_resonant_fzero_uniform_Koszul import echelon').replace('def construct(root):','def build_Szero_K_tensors(root):').replace(" print('FRESH_GENERIC_K_TENSOR_RELATIONS_READY',time.monotonic()-st,flush=True)\n",'')
# The parent constructor is recreated here to bind the actual tensors, rather than importing work scripts.
seed=Path('work/5345_Szero_K_n5_seed.py').read_text();seed=seed[seed.index('st=time.monotonic();'):];seed=seed.replace("fresh_Szero_sources('.')",'fresh_Szero_sources(root)');seed=seed[:seed.index(";Path('work/5345")]+"\nreturn report\n"
seed='def verify_Szero_K_seed(root):\n'+''.join(' '+q+'\n' for q in seed.splitlines())
act=Path('work/5347_Szero_K_tensor_actions.py').read_text();act=act[act.index("pc=fmpq_mpoly_ctx"):];act=act.replace("json.load(open('research_inputs/", "json.load(open(Path(root)/'research_inputs/") # paths close unchanged
act=act[:act.index(";Path('work/5347")]+"\nreturn report\n";act=act.replace("print('ACTUAL_J_COORDINATE_MATCH','r_sign',sg,'scalar',str(scale),'scalar_minus_h2',scale==-h*h,time.monotonic()-st,flush=True)","assert sg==1 and scale==-h*h")
act='def verify_Szero_K_actions(root,d):\n st=time.monotonic();F=d[\'F\'];B=d[\'B\'];h=d[\'h\'];r=d[\'r\'];V=d[\'V\'];W=d[\'W\'];x=d[\'x\'];y=d[\'y\'];ii=d[\'ii\'];z=F.zero\n'+''.join(' '+q+'\n'for q in act.splitlines())
flat=Path('work/5350_K_flat_rank_probe.py').read_text();flat=flat[flat.index("assert all(W["):];flat=flat.replace('from first_I_resonant_fzero_uniform_Koszul import echelon\n','');flat=flat[:flat.index(";Path('work/5350")]+"\nreturn report\n";flat=flat.replace(";print(n,out[-1],time.monotonic()-st,flush=True)",'')
flat='def verify_Szero_K_flattenings(d):\n st=time.monotonic();F=d[\'F\'];W=d[\'W\'];i=d[\'ii\'];z,o=F.zero,F.one\n'+''.join(' '+q+'\n'for q in flat.splitlines())
norm=Path('work/5349_K_normalization_probe.py').read_text();norm=norm[norm.index('st=time.monotonic();'):norm.index("Path('work/5349")];norm+='return out\n';norm='def verify_Szero_K_normalization():\n'+''.join(' '+q+'\n'for q in norm.splitlines())
header='''"""Original Szero K-family: a certified AS seed, local flatness and actual normalizer actions.

Generic AS regularity uses the written degreewise bar specialization proof.
No all-closed Koszul or all-closed AS sufficiency claim is made.
"""\n'''
base=base.replace('from flint import fmpq_mpoly_ctx,fmpq_mpoly','from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat\nfrom first_I_tzero_Szero_Hunit_exclusion import fresh_Szero_sources')
Path('code/first_I_tzero_Szero_K_geometry.py').write_text(header+base+'\n'+seed+'\n'+act+'\n'+flat+'\n'+norm)
print('HELPER_WRITTEN')
