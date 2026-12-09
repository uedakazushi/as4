from pathlib import Path
import json,gzip,datetime,hashlib,shutil
now=datetime.datetime.now(datetime.timezone.utc).isoformat();dest=Path('research/experiments/checkpoint_5432');dest.mkdir(exist_ok=True)
qa=json.load(open('work/5425_global_orbit_surface_746_PDF_QA.json'));assert [r['pages']for r in qa]==[46,1319,1316]
for r in qa:assert hashlib.sha256(Path(r['document']+'.pdf').read_bytes()).hexdigest()==r['pdf_sha256']
slug='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_global_orbit_surface';inp=json.load(open('research_inputs/'+slug+'.json'))
for p,h in inp['pinned_sha256'].items():assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==h
summary='Formal746 COMPLETE/native0.245748956s/ALL3matchingPDF46/1319/1316. FirstI t0 Sunit candidates on U: original Punit iff alpha=-4u+3v-1!=0. Exact sourcebound LaurentP and Sylvester resultant with F=alpha²z²+2bz+T, alpha0 finiteS1 Pidentically0. All12compact/all256tensor actualD/J actions, complete within-AS isomorphism invariants (u+1/u,v+(1+v-u)/u,xy,z), AutGm ifz!=0 elseGmμ2; Szero/Sunit AS noniso andoppositeNakdistinct. AS sufficiency atALLclosedsurfacepoints remainsOPEN. All263pinsunchanged; wholeproof+adjacentnotes1233-1237andplan5-6ACTUALLYVIEWED; refsunique/stable/blankauthors/hboxes0,3,3. FullAS4/audit/noveltyOPEN. WIP747 rationalquadricchart genericpointconstructionPASS8.26s; NO universalKoszulcertificate yet.'
next_action='CONTINUE747 universal finiteKoszulfiltration, not wholeclassificationdone. Bestwork5431_rational_quadric_generic_point.py (sourcebuilder W/R exactfrom745 fullglobalN): scaleactualgenerators P(H)=diag(1,H^-5,H^-2,H^-1), tensor H³P(H)^4W, so u=H³,v=H²y,c=C/H,r=f/H allcoeffnoHcube. LCfirst6 basis normalizedbyexactCSSinverse. BaseQQ(i)(u,s), v=-(s²+2(u-1)s+4u+1)/(s²-3), eta=(u-1)+s(v+1), eta²=D2=u²-4uv-6u+3v²+2v. z=(-b+4(u-1)eta)/alpha², r²=z (singlequadratic). Point_quadratic copiedlocallyfromimmutableparent withnestedcoercionIteratedQuadraticAlgebra andTRANSFORMEDup/um=[0,u,±i,0]; extra pointquadratic Q/F needed; chart0 PASS8.256s inclallminors exactsourcebound. Work5431json/cachesencodeallfield/pnt. Pointcycle and197norm/11ideal/154rankcertificate NEXT. Parentapolar_finite_filtration_basis_trace.certify usesmodsampleONLYpivotchoice, allrecon/colons exactchar0. NextbuildQrelations/W, points up/um+4sigma cycle, samplep1009orotherallquadraticroots; freshnativewithoutwrapperparents. Genericpoint old5430 twoquadraticbase timedout45 duringpolynomialrowreduce; rationalchart fixes. 5428 initialfailure leftnull wrongunscaledup/um NOTASfailure. Rationalchart s²!=3 only; secondchart t=(eta+(u-1))/(v+1) givesv=-(t²-2(u-1)t+4u+1)/(t²-3). Twocharts fail at isolatedeta0,u²+14u+1=0,v=(2u-1)/3; THESEpoints UandNOTGamma, needexplicitfiniteexceptionAS test. D2=0 branchwholecurve allowed; rationalparamchartdoescoverexceptisolatedpoints. Needallclosedlocalizationnormcovers: b²-alpha²T=16(u-1)²D2; Gamma pullback u²G=-((u-v)²-8u)*T. f0/globalgfixedAS already737, GammaAS736, SzeroKallAS742; mainalpha0P0ignore. gcd ofpolysintwovars doesNOTexclude finitecommonzeros; curvepointmodpositive onlygenericnotallclosed. NoASsufffromflatFrobenius/genericKoszulalone. Allparentsthrough746immutableafterpush, no wrapperreruns. Noagents/mainnormalHTTPS30min/noPR/Actions/authchanges/fullmakeverify. AllAS4/audit/noveltyOPEN.'
p=Path('research/STATE.json');d=json.loads(p.read_text());d['migration_status'].update(local_repository='main746_global_orbit_surface_matchingPDFcomplete',local_exact_verification=summary);d['last_checkpoint'].update(kind='formal746_global_orbit_surface_complete_matchingPDFcomplete',summary=summary,next_action=next_action);d['last_checkpoint']['verification'].append(summary)
for t in d['tasks']:
 if t.get('id')=='COVERAGE-001':t['progress_artifacts'].append('research/proofs/'+slug.upper()+'.tex');t['attempts'].append({'date':'2026-11-04','outcome':summary})
p.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
p=Path('research/CLAIMS.json');d=json.loads(p.read_text());assert len(d['claims'])==746
for e in d['claims'][-1]['evidence']:
 if e['path']=='code/verify_'+slug+'.py':e['locator']='263pins/native0.245748956s (own746 rerun after mathscr->mathcal TeX fix; no parent writer rerun)'
d['claims'][-1]['evidence'].append({'path':str(dest/'5425_global_orbit_surface_746_PDF_QA.json'),'locator':'ALL3matching74646/1319/1316; wholeproof+adjacentnotes1233-1237andplan5-6actuallyviewed; refsunique/stable/blankauthors/hboxes0,3,3; all263pinsunchanged'});p.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
head=now+' — '+summary+'\n\nNext: '+next_action+'\n\n--- Previous checkpoint ---\n'
for name in ['README.md','research/HANDOFF.md','research/TASKS.md']:
 p=Path(name);p.write_text(head+p.read_text())
for i in range(5418,5433):
 for p in Path('work').glob(str(i)+'_*'):
  if p.suffix not in ['.py','.cpp','.txt','.json','.gz','.stdout','.stderr']:continue
  if p.stat().st_size>100000 and p.suffix!='.gz':
   with gzip.GzipFile(str(dest/(p.name+'.gz')),'wb',mtime=0)as f:f.write(p.read_bytes())
  else:shutil.copy2(p,dest/p.name)
(dest/'PDF_VISUAL_QA.json').write_text(json.dumps({'matching746all3pages':[46,1319,1316],'whole_new_proof_and_adjacent_notes_pages_actually_viewed':[1233,1234,1235,1236,1237],'plan_pages_actually_viewed':[5,6],'stable_unique_references':True,'blank_authors':True,'baseline_hboxes':[0,3,3],'all_263_pins_unchanged':True},indent=2)+'\n')
(dest/'README.txt').write_text(now+'\n'+summary+'\n\nNEXT\n'+next_action+'\n');print(summary)
