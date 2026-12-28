"""Random configurations of the DESeq2 option, for comparison with DESeq2 in R: generator.
Usage: python3 gen_configs.py <counts dir> <designs dir> <demo dir> [seed]
Writes work/<load>.matrix.tsv, work/<load>.design.tsv and work/configs.json.
Counts: GSE63310 (the repository's demo, all genes) and four public human skin datasets as fetched by
tests/engine/fetch_data.py (GSE83645 all 25 samples; random subsets of GSE54456, GSE186063 and GSE121212), each
human matrix reduced to 8,000 randomly drawn genes with at least one count, to bound the running time."""
import json, os, sys, random
import numpy as np, pandas as pd
CNT, DES, DEMO = sys.argv[1:4]; SEED = int(sys.argv[4]) if len(sys.argv) > 4 else 20261216
rng = random.Random(SEED); nrng = np.random.default_rng(SEED)
W = os.path.join(os.path.dirname(os.path.abspath(__file__)), "work"); os.makedirs(W, exist_ok=True)
def eng_design(n):
    D = pd.read_csv(os.path.join(DES, n + "_design.csv"), header=None, index_col=0, dtype=str, keep_default_na=False).T
    D.columns = ["sample"] + list(D.columns[1:]); return D.reset_index(drop=True)
def eng_matrix(n): return pd.read_csv(os.path.join(CNT, n + ".tsv"), sep="\t", index_col=0)
def sub(D, fac, per):
    pick = []
    for g, d in D.groupby(fac, sort=True): pick += rng.sample(list(d.index), min(per, len(d)))
    return D.loc[sorted(pick)].reset_index(drop=True)
def genes(M, n=8000):
    M = M[M.sum(axis=1) > 0]; return M.iloc[sorted(rng.sample(range(len(M)), min(n, len(M))))]
LOADS = []   # name, matrix, design, factor, real covariates
demo = pd.read_csv(os.path.join(DEMO, "GSE63310_counts.tsv"), sep="\t", index_col=0)
dd = pd.read_csv(os.path.join(DEMO, "GSE63310_design.tsv"), sep="\t", dtype=str, keep_default_na=False)
dd["lane"] = dd["sample"].map(dict(GSM1545535="L004",GSM1545536="L004",GSM1545538="L004",GSM1545539="L006",GSM1545540="L006",GSM1545541="L006",GSM1545542="L006",GSM1545544="L008",GSM1545545="L008"))
LOADS.append(("GSE63310", demo, dd[["sample","celltype","lane"]], "celltype", ["lane"]))
d = eng_design("GSE83645"); LOADS.append(("GSE83645", genes(eng_matrix("GSE83645")[d["sample"].tolist()]), d, "Cond", ["Patient", "Site"]))
d = sub(eng_design("GSE54456"), "Cond", 12); LOADS.append(("GSE54456_sub24", genes(eng_matrix("GSE54456")[d["sample"].tolist()]), d, "Cond", []))
d = sub(eng_design("GSE186063"), "Type", 10); LOADS.append(("GSE186063_sub30", genes(eng_matrix("GSE186063")[d["sample"].tolist()]), d, "Type", ["Sex", "Age", "Pair"]))
d = sub(eng_design("GSE121212"), "Group", 6); LOADS.append(("GSE121212_sub36", genes(eng_matrix("GSE121212")[d["sample"].tolist()]), d[["sample","Group","Disease","Skin"]], "Group", ["Disease", "Skin"]))
SYN = ["zCont", "zCat3", "zMiss", "zAlias", "zPartial"]
def add_synthetic(D, fac):
    n = len(D); g = D[fac].tolist(); D = D.copy()
    D["zCont"] = [f"{v:.2f}" for v in nrng.normal(50, 10, n)]
    D["zCat3"] = [rng.choice(["x", "y", "z"]) for _ in range(n)]
    D["zMiss"] = [("NA" if rng.random() < 0.12 else f"{v:.1f}") for v in nrng.normal(7, 1, n)]
    D["zAlias"] = ["k_" + v for v in g]                                             # identical to the groups
    first = sorted(set(g))[0]; D["zPartial"] = [("b1" if v == first else rng.choice(["b1", "b2"])) for v in g]   # confounded with one group only
    return D
configs = []
for (name, M, D, fac, real) in LOADS:
    D = add_synthetic(D, fac); M = M.loc[:, D["sample"].tolist()]
    M.to_csv(os.path.join(W, name + ".matrix.tsv"), sep="\t"); D.to_csv(os.path.join(W, name + ".design.tsv"), sep="\t", index=False)
    ok = [k for k, v in D[fac].value_counts().items() if v >= 2 and k != "NA"]; pool = real + SYN
    for i in range(30):
        A, B = rng.sample(sorted(ok), 2)
        cov = rng.sample(pool, rng.choices([0, 1, 2], [0.35, 0.45, 0.2])[0])
        treat = rng.random() < 0.35; thr = rng.choice([0.5, 1, 1.5]) if treat else rng.choice([0, 0.58, 1, 2])
        excl = rng.sample(D["sample"].tolist(), rng.choices([0, 1, 2, 3], [0.55, 0.2, 0.15, 0.1])[0])
        configs.append(dict(id=f"{name}#{i}", load=name, A=A, B=B, fit=rng.choice(["all", "pair"]), cov=cov, treat=treat, thr=thr, fdr=rng.choice([0.01, 0.05, 0.1]), excl=excl))
json.dump(dict(seed=SEED, loads=[dict(name=n, factor=f, genes=len(M), samples=len(D)) for (n, M, D, f, r) in LOADS], configs=configs), open(os.path.join(W, "configs.json"), "w"), indent=0)
print(len(LOADS), "loads,", len(configs), "configurations")
