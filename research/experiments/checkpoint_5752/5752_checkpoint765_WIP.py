from pathlib import Path
import json,hashlib,datetime,shutil,gzip
now=datetime.datetime.now(datetime.timezone.utc).isoformat();reports=[json.load(open('work/'+n))for n in ['5745_large_full_polynomial_membership.json','5745_small_full_polynomial_membership.json','5750_small_generic_rank_upper.json']];assert all(r['status'].startswith('PASS')for r in reports);assert len(json.load(open('research/CLAIMS.json'))['claims'])==764
summary='WIP765 (full closed classification UNVERIFIED): exact generic original fiveL membership A1128*NY=PL on ALL1365rows, D98/NY104, native34.918s PASS; conditional nextfourL membership on ALL210rows from435restrictedoriginalQ/Phi sources,194selected,D99/NY108,native7.891s PASS. Generic ALL435 smallsource rankEXACT194 proved by16independent polynomialleftkernels,D12/NN16,ALL435columns checked,native5.818s PASS. These are exact polynomial identities, not finitepointagreement. Literal numeratorwitnesschunks archived(about51MB), raw point samples localonly/repro+SHAmanifests. Positive extra source q=sum537missingcolumns restoresselectedrank1128 atoneFp rootofeach7tau+65/F12/F74 factor; GENERIC qmembership NOTYETproved, no closedexhaustion claim. Hquadratic selectedrank1128 positive. Generic+closedrankextension strategy recorded. Failed95secSingular/65secFLINTpolysolve recorded. 764formalclaims/3matching764PDFs47/1350/1347 unchanged; fullAS4/audit/noveltyOPEN.'
next_action=Path('work/5752_verified_and_remaining_765.txt').read_text()+'\nImmediate: 5751ones EXTRAq allthreepositive ranksPASS. Prove genericAselected*z=q byoneRHS exactQQtau samples (sameAA selected762rows/1128cols),220nodes/100sec boundedchunks; reconstructcommonD/NN andverifyALL1365rows. ThenrankupperofAunionproven1128, closedpositivecoverageartifact factors valid. DoNOTassume originalall1665upperrank withoutproof. Continue rankextension/regularrowbasis/smallallclosed/conics andtau2originalclosedcase; fullr2linecandidate classificationafterthat. Noformal765claimyet. Lastsuccessfulpush80d9a58a9f5bfb046cfea07868869bfc1d165f49 at09:45:13Z; currentWIPpushresets30m. Noagents/PR/force/oldwrapper/fullmakeverify. Continueaftercheckpoint.'
p=Path('research/STATE.json');d=json.loads(p.read_text());d['migration_status'].update(local_repository='main764_formal_plus_WIP765_verified_generic_membership',local_exact_verification=summary);d['last_checkpoint'].update(kind='WIP765_verified_generic_membership_closed_exhaustion_unverified',summary=summary,next_action=next_action,remote_push_pending=True,execution_status='active_continuous_research',runtime_status='active',new_formal_claim_count=764,active_verification='765 exactgeneric5L/4L/rank194 PASS; genericq/closedexhaustionUNVERIFIED',PDF_status='764 matching47/1350/1347 unchanged',archive='research/experiments/checkpoint_5752');d['last_checkpoint']['verification'].append(summary);p.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
head=now+' — '+summary+'\n\nNext: '+next_action+'\n\n--- Previous checkpoint ---\n'
for fn in ['README.md','research/HANDOFF.md','research/TASKS.md']:
 p=Path(fn);p.write_text(head+p.read_text())
dest=Path('research/experiments/checkpoint_5752');dest.mkdir(exist_ok=True)
for i in range(5725,5753):
 for p in Path('work').glob(str(i)+'_*'):
  if not p.is_file()or p.suffix not in ['.py','.cpp','.txt','.json','.gz','.sing']:continue
  if p.name=='5733_double_tau_small_matrix.txt':continue
  if p.stat().st_size>100000 and p.suffix!='.gz':
   with gzip.GzipFile(str(dest/(p.name+'.gz')),'wb',mtime=0)as out:out.write(p.read_bytes())
  else:shutil.copy2(p,dest/p.name)
chunks=[]
for folder in sorted(Path('work').glob('5743_*_numerator_chunks_*')):
 if not folder.is_dir():continue
 target=dest/'literal_witness_chunks'/folder.name;target.mkdir(parents=True,exist_ok=True)
 for p in sorted(folder.glob('*.json.gz')):
  shutil.copy2(p,target/p.name);chunks.append({'work_path':str(p),'archived_path':str(target/p.name),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
(dest/'literal_witness_chunks_manifest.json').write_text(json.dumps(chunks,indent=2)+'\n')
raw=[]
for name in ['5721_double_tau_samples','5737_small_tau_samples','5746_small_kernel_samples']:
 for p in sorted((Path('work')/name).glob('*.json.gz')):raw.append({'path':str(p),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
(dest/'raw_point_samples_local_only_manifest.json').write_text(json.dumps({'status':'EXACT_POINTS_NOT_GENERIC_PROOF','raw_not_archived':True,'repro_scripts':['5721','5723','5737','5746'],'samples':raw},indent=2)+'\n');(dest/'README.txt').write_text(now+'\n'+summary+'\n\nNEXT\n'+next_action+'\n');print(summary);print('ARCHIVED_LITERAL_BYTES',sum(r['bytes']for r in chunks),'RAW_SAMPLES_MANIFEST_COUNT',len(raw))
