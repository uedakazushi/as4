from pathlib import Path
import gzip,subprocess,io
oldopen=gzip.open
def physical_open(path,mode='rb',*args,**kwargs):
 if mode=='rb'and Path(path).read_bytes()[:4]==bytes.fromhex('28b52ffd'):
  return io.BytesIO(subprocess.run(['zstd','-d','-c',str(path)],capture_output=True,check=True).stdout)
 return oldopen(path,mode,*args,**kwargs)
gzip.open=physical_open
s=Path('work/7860_streamed_batch_independent_controls.py').read_text()
s=s.replace('7860_triangular','7987_triangular').replace('work/7860_','work/7987_')
s=s.replace('work/7858_stream_S21_small_pool_batch_Gauss','work/7985_codec').replace('work/7859_replay_stream_S21_small_pool_batch','work/7986_codec')
s=s.replace('_matrix.bin.gz','_matrix.bin.zst').replace("parent=initial+'_matrix.bin.zst'","parent=initial+'_matrix.bin.gz'")
s=s.replace("Path(producer+'.cpp')","Path('work/7985_small_pool_codec.cpp')").replace("Path(verify+'.cpp')","Path('work/7986_small_pool_codec.cpp')")
exec(compile(s,'small_pool_codec_same_independent_controls','exec'))
