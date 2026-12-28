# Planted effects by binomial thinning on real null splits, analysed in the application by the moderated t, voom and DESeq2.
# Design as in validation/freeze/CALIBRATION_FREEZE.md (gene level): for each split of 2n samples of one pool, 10% of the genes
# that pass filterByExpr on the split receive a log2 effect ~ N(0, 0.8^2); counts are thinned as seqgendiff::thin_diff(relative=TRUE)
# does for a two-group design (the group in which the gene is lower is thinned with probability 2^-|effect|; the other group and
# all genes without an effect are left unchanged). The thinning here is done with numpy, so the replicates are not those of the
# frozen study, although the splits of GSE54456_normal are the same.
# Usage: python3 sim.py <part> <parts> [replicates per cell = 30] [counts dir] [application html]
#   counts dir: GSE54456.tsv, GSE121212.tsv, GSE186063.tsv (NCBI-generated GEO count files, as fetched by tests/engine/fetch_data.py)
#   application html: a build that needs no network (dist/benchside-offline.html)
# Writes sim_res_<part>.jsonl beside this file; analyse.py summarises.
import json, os, sys, time, numpy as np
from playwright.sync_api import sync_playwright
O=os.path.dirname(os.path.abspath(__file__))+"/"; ROOT=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
S4=(sys.argv[4] if len(sys.argv)>4 else os.path.join(ROOT,"tests","engine","data")).rstrip("/")+"/"
APPHTML=os.path.abspath(sys.argv[5] if len(sys.argv)>5 else os.path.join(ROOT,"dist","benchside-offline.html"))
POOLS=json.load(open(O+"../deseq2_null/pools.json")); ACC={"GSE54456_normal":"GSE54456","GSE121212_CTRL":"GSE121212","GSE121212_PSOnl":"GSE121212","GSE186063_nonles":"GSE186063"}
part,parts=int(sys.argv[1]),int(sys.argv[2]); RG=int(sys.argv[3]) if len(sys.argv)>3 else 30
PI0=0.9; SD=0.8
specs=[]
for pool in ACC:
    for n in (3,5,10):
        for seed in range(RG):
            rng=np.random.default_rng([sum(map(ord,pool)), n, seed, 9001]); s=[str(x) for x in rng.choice(POOLS[pool]["samples"],2*n,replace=False)]
            specs.append(dict(pool=pool,n=n,seed=seed,A=s[:n],B=s[n:],rseed=int(rng.integers(1,2**31-1))))
out=O+f"sim_res_{part}.jsonl"
done=set()
if os.path.exists(out):
    for l in open(out):
        r=json.loads(l); done.add((r["pool"],r["n"],r["seed"]))
jobs=[sp for i,sp in enumerate(specs) if i%parts==part and (sp["pool"],sp["n"],sp["seed"]) not in done]
jobs.sort(key=lambda s:(s["seed"], s["n"]))          # every cell grows together, so an interrupted run is balanced
MAT={}
def mat(acc):
    if acc not in MAT:
        L=open(S4+acc+".tsv").read().split("\n"); L=[l for l in L if l]; h=L[0].split("\t"); ids=[]; rows=[]
        for l in L[1:]:
            c=l.split("\t"); ids.append(c[0]); rows.append(c[1:])
        MAT[acc]=(h, ids, np.array(rows, dtype=np.int64))
    return MAT[acc]
LOAD="""([MT,DT])=>{ el("species").value="human"; useBuiltinAnno(); el("normsel").value="tmm"; el("fmode").value="fbe";
  loadFromText(MT, DT); applyFactor("Grp"); GROUPTYPE="auto"; analyzeNow(); el("selA").value="A"; el("selB").value="B"; el("selFDR").value="0.05"; el("fcthr").value="1"; DECOVSEL=[]; DETREAT=false; return Array.from(IDS); }"""
FIT="""()=>{ const out={}; for(const m of ["mod","voom","deseq2"]){ deMethod=m; DEMETHOD_SET=true; deKey=""; const r=computeDE(); if(r.err){ out[m]={err:r.err}; continue; }
    const q=r.ebQ||r.q, s=[], d=[]; for(let g=0;g<nG;g++) if(!(r.na&&r.na[g])&&q[g]<=0.05){ s.push(IDS[g]); d.push(Math.sign(r.lfc[g])); }
    out[m]={sig:s, dir:d, fitted:deMethod}; } return out; }"""
def text(h, ids, M, cols):
    return "\t".join([h[0]]+[h[1+c] for c in cols])+"\n"+"\n".join(i+"\t"+"\t".join(map(str,r)) for i,r in zip(ids, M[:,cols].tolist()))+"\n"
with sync_playwright() as pw:
    b=pw.chromium.launch(); page=None; used=0; t0=time.time()
    for sp in jobs:
        if page is None or used>=12:
            if page: page.close()
            page=b.new_page(); used=0; page.goto("file://"+APPHTML); page.wait_for_function("()=>{ try{ return typeof useBuiltinAnno==='function' && (BMAPCACHE, true); }catch(e){ return false; } }", timeout=60000); page.wait_for_timeout(300)
        used+=1; h,ids,M=mat(ACC[sp["pool"]]); s=sp["A"]+sp["B"]; cols=[h.index(x)-1 for x in s]; n=sp["n"]
        DT=","+",".join(s)+"\nGrp,"+",".join(["A"]*n+["B"]*n)+"\n"
        try:
            kept=page.evaluate(LOAD, [text(h,ids,M,cols), DT])
            rng=np.random.default_rng([sp["rseed"], 4242]); kept=[str(k) for k in kept]
            nn=rng.choice(len(kept), round((1-PI0)*len(kept)), replace=False); coef=rng.normal(0, SD, len(nn)); pos={g:i for i,g in enumerate(ids)}
            Mt=M[:,cols].copy(); truth={}
            for k,cf in zip(nn, coef):
                r=pos[kept[k]]; q=2.0**(-abs(cf)); tgt=slice(0,n) if cf>0 else slice(n,2*n)      # effect > 0: B higher, so A is thinned
                Mt[r,tgt]=rng.binomial(Mt[r,tgt], q); truth[kept[k]]=float(cf)
            MT2="\t".join([h[0]]+s)+"\n"+"\n".join(i+"\t"+"\t".join(map(str,r)) for i,r in zip(ids, Mt.tolist()))+"\n"
            tested=page.evaluate(LOAD, [MT2, DT]); res=page.evaluate(FIT)
            rec=dict(pool=sp["pool"], n=n, seed=sp["seed"], kept=len(kept), tested=[str(x) for x in tested], truth=truth, **res)
        except Exception as e:
            rec=dict(pool=sp["pool"], n=n, seed=sp["seed"], error=str(e)[:300]); page=None
        open(out,"a").write(json.dumps(rec)+"\n")
    print("part",part,"jobs",len(jobs),"sec",round(time.time()-t0)); b.close()
