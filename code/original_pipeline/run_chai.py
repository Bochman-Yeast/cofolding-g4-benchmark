import os, threading, concurrent.futures.thread, multiprocessing, logging
if not hasattr(os,"register_at_fork"):
    os.register_at_fork=lambda **k: None

import sys, time, torch, pathlib, json, traceback
from pathlib import Path
from chai_lab.chai1 import run_inference
inp=Path(sys.argv[1]); out=Path(sys.argv[2]); lim=int(sys.argv[3]) if len(sys.argv)>3 else 10**9
out.mkdir(parents=True,exist_ok=True)
files=sorted(inp.glob('*.fasta'))[:lim]
log=open(out/'chai_run.log','a')
for f in files:
    d=out/f.stem
    if (d/'DONE').exists(): continue
    t0=time.time()
    try:
        c=run_inference(fasta_file=f,output_dir=d,num_trunk_recycles=3,num_diffn_timesteps=200,num_diffn_samples=5,seed=1,device=torch.device('cuda:0'),use_esm_embeddings=False)
        (d/'DONE').write_text('ok')
        log.write(f'{f.stem}\tok\t{time.time()-t0:.1f}\n')
    except Exception as e:
        log.write(f'{f.stem}\tERR\t'+traceback.format_exc().replace(chr(10),' | ')[-900:]+'\n')
    log.flush()
