"""Planted-effect simulation: summary tables from sim_res_*.jsonl (written by sim.py).
Usage: python3 analyse.py    -> sim_replicates.csv, sim_summary.csv, sim_by_n.csv, sim_vs_frozen.csv
A gene is called at adjusted p <= 0.05 (Benjamini-Hochberg; for DESeq2 after independent filtering), with no fold-change
threshold. FDP = called genes without a planted effect / called genes (0 when none is called); power = called genes with a
planted effect / tested genes with a planted effect; sign error = a called gene with a planted effect whose estimated
direction is opposite to the planted one."""
import json, glob, os, numpy as np, pandas as pd
O=os.path.dirname(os.path.abspath(__file__))+"/"
rows=[]
for f in sorted(glob.glob(O+"sim_res_*.jsonl")):
    for l in open(f):
        r=json.loads(l)
        if "error" in r: continue
        tested=set(r["tested"]); truth={g:v for g,v in r["truth"].items() if g in tested}; big={g for g,v in truth.items() if abs(v)>=1}
        for m in ("mod","voom","deseq2"):
            x=r[m]
            if "err" in x: continue
            sig=x["sig"]; d=dict(zip(sig,x["dir"])); R=len(sig); TP=[g for g in sig if g in truth]; V=R-len(TP)
            rows.append(dict(pool=r["pool"],n=r["n"],seed=r["seed"],method=m,fitted=x["fitted"],tested=len(tested),nonnull=len(truth),nonnull_big=len(big),R=R,V=V,TP=len(TP),
                TP_big=sum(1 for g in TP if g in big),sign_err=sum(1 for g in TP if np.sign(truth[g])!=d[g]),FDP=V/R if R else 0.0,power=len(TP)/len(truth),power_big=(sum(1 for g in TP if g in big)/len(big)) if big else np.nan))
D=pd.DataFrame(rows); D.to_csv(O+"sim_replicates.csv",index=False)
se=lambda v:v.std(ddof=1)/np.sqrt(len(v))
S=D.groupby(["pool","n","method"]).agg(replicates=("FDP","size"),mean_FDP=("FDP","mean"),se_FDP=("FDP",se),median_FDP=("FDP","median"),reps_FDP_over_010=("FDP",lambda v:int((v>0.10).sum())),
    pooled_FDR=("V","sum"),totR=("R","sum"),mean_R=("R","mean"),mean_V=("V","mean"),median_V=("V","median"),mean_power=("power","mean"),mean_power_big=("power_big","mean"),sign_errors=("sign_err","sum"),mean_nonnull=("nonnull","mean")).reset_index()
S["pooled_FDR"]=S["pooled_FDR"]/S["totR"].clip(lower=1); S.to_csv(O+"sim_summary.csv",index=False)
N=D.groupby(["n","method"]).agg(mean_FDP=("FDP","mean"),se_FDP=("FDP",se),pooled_V=("V","sum"),pooled_R=("R","sum"),mean_power=("power","mean"),mean_power_big=("power_big","mean"),sign_errors=("sign_err","sum"),TP=("TP","sum"),
    reps=("FDP","size"),reps_over_010=("FDP",lambda v:int((v>0.10).sum())),reps_over_005=("FDP",lambda v:int((v>0.05).sum()))).reset_index()
N["pooled_FDR"]=N.pooled_V/N.pooled_R; N.to_csv(O+"sim_by_n.csv",index=False)
F=pd.read_csv(O+"../freeze/CALIBRATION_FREEZE_power_summary.csv"); F=F[(F.sim=="gene")&F.method.isin(["mod","voom"])][["pool","n","method","mean_FDP","mean_power","mean_R"]]
S[S.method.isin(["mod","voom"])][["pool","n","method","mean_FDP","mean_power","mean_R"]].merge(F,on=["pool","n","method"],suffixes=("_here","_frozen")).to_csv(O+"sim_vs_frozen.csv",index=False)
print(N.round(4).to_string())
