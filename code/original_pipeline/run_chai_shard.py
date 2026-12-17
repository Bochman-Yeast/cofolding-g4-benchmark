import sys, time, torch, traceback
from pathlib import Path
from chai_lab.chai1 import run_inference
inp=Path(sys.argv[1]); out=Path(sys.argv[2]); budget=float(sys.argv[3]); dev=sys.argv[4] if len(sys.argv)>4 else 'cuda:0'
out.mkdir(parents=True,exist_ok=True); log=open(out/'chai_run.log','a'); t_start=time.time()
for f in sorted(inp.glob('*.fasta')):
    d=out/f.stem
    if (d/'DONE').exists(): continue
    if time.time()-t_start>budget: break
    t0=time.time()
    try:
        run_inference(fasta_file=f,output_dir=d,num_trunk_recycles=3,num_diffn_timesteps=200,num_diffn_samples=5,seed=1,device=torch.device(dev),use_esm_embeddings=False)
        (d/'DONE').write_text('ok'); log.write(f"{f.stem}\tok\t{time.time()-t0:.1f}\n")
    except Exception:
        log.write(f"{f.stem}\tERR\t"+traceback.format_exc().replace(chr(10),' | ')[-500:]+"\n")
    log.flush()
