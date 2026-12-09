(async()=>{
 const cwd='/workspace/as4', prefix='work/8382_transfer', repo='uedakazushi/as4';
 async function command(cmd,max=20000){
  const r=await tools.exec_command({cmd,workdir:cwd,yield_time_ms:10000,max_output_tokens:max});
  if(r.exit_code!==0)throw Error('Local command did not finish successfully: '+cmd+' '+r.output.slice(-1000));
  return r.output;
 }
 async function persist(path,obj){
  const s=JSON.stringify(obj,null,2)+'\n';
  const r=await tools.apply_patch('*** Begin Patch\n*** Add File: '+cwd+'/'+path+'\n'+s.split('\n').map(x=>'+'+x).join('\n')+'\n*** End Patch');
  if(r?.isError)throw Error('Receipt write failed');
 }
 function data(r){if(r.isError)throw Error(JSON.stringify(r));return r.structuredContent;}
 async function ref(){return JSON.parse(data(await tools.mcp__codex_apps__github_fetch({url:'https://api.github.com/repos/'+repo+'/git/ref/heads/main'})).content);}
 const m=JSON.parse(await command('cat '+prefix+'_manifest.json',200000));
 if((await ref()).object.sha!==m.base)throw Error('Remote changed before upload; inspect before retry');
 let uploaded=JSON.parse(await command('cat '+prefix+'_uploaded_blobs.json',200000));
 for(let start=0;start<m.new_blobs.length;start+=4){
  const results=await Promise.allSettled(m.new_blobs.slice(start,start+4).map(async(a,j)=>{
   if(uploaded[a.sha])return a.sha;
   let b64='';
   for(let at=0;at<a.size;at+=524286){
    const part=(await command('python work/8382_exact_Git_app_checkpoint.py chunk '+(start+j)+' '+at+' 524286',1000000)).trim();
    if(!/^[A-Za-z0-9+/]*={0,2}$/.test(part))throw Error('Invalid/truncated base64');
    b64+=part;
   }
   if(b64.length!==4*Math.ceil(a.size/3))throw Error('Blob length mismatch');
   const r=data(await tools.mcp__codex_apps__github_create_blob({repository_full_name:repo,encoding:'base64',content:b64}));
   if(r.sha!==a.sha)throw Error('Uploaded blob SHA mismatch');return a.sha;
  }));
  for(const r of results){if(r.status!=='fulfilled')throw r.reason;uploaded[r.value]=true;}
  await persist(prefix+'_uploaded_blobs.json',uploaded);
  notify('Verified Git blob upload '+Math.min(start+4,m.new_blobs.length)+'/'+m.new_blobs.length);
 }
 const t=data(await tools.mcp__codex_apps__github_create_tree({repository_full_name:repo,base_tree_sha:m.base_tree,tree_elements:m.tree_elements}));
 if(t.sha!==m.tree)throw Error('Remote tree differs from committed local tree');
 const c=data(await tools.mcp__codex_apps__github_create_commit({repository_full_name:repo,parent_sha:m.base,tree_sha:m.tree,message:m.message}));
 const raw=JSON.parse(data(await tools.mcp__codex_apps__github_fetch({url:'https://api.github.com/repos/'+repo+'/git/commits/'+c.sha})).content);
 if(raw.sha!==c.sha||raw.tree.sha!==m.tree)throw Error('Commit metadata mismatch');
 await persist(prefix+'_remote_commit.json',raw);
 text(await command('python work/8382_exact_Git_app_checkpoint.py reconstruct',3000));
 if((await ref()).object.sha!==m.base)throw Error('Remote changed after upload; no ref update');
 const updated=await tools.mcp__codex_apps__github_update_ref({repository_full_name:repo,branch_name:'main',sha:c.sha,expected_sha:m.base,force:false});data(updated);
 const verified=await ref();if(verified.object.sha!==c.sha)throw Error('Remote save not verified');
 await persist(prefix+'_verified_remote_ref.json',verified);
 text(await command('python work/8382_exact_Git_app_checkpoint.py align',3000));
 text({status:'PASS_AUTHORIZED_EXACT_TREE_MAIN_FAST_FORWARD_REMOTE_VERIFIED',sha:c.sha,tree:m.tree});
})()
