"""Random configurations of the DESeq2 option: the application against DESeq2 in R.
Usage: python3 compare.py     (reads work/configs.json, work/app.jsonl, work/ref_*.jsonl; writes work/comparison.csv, work/summary.json)"""
import json, glob, os, csv, math
W = os.path.join(os.path.dirname(os.path.abspath(__file__)), "work")
spec = json.load(open(os.path.join(W, "configs.json")))
app = {json.loads(l)["id"]: json.loads(l) for l in open(os.path.join(W, "app.jsonl")) if l.strip()}
ref = {}
for f in glob.glob(os.path.join(W, "ref_*.jsonl")):
    for l in open(f):
        if l.strip(): r = json.loads(l); ref[r["id"]] = r
rows = []
def mx(a, b, rel):
    m = 0.0; na = 0
    for x, y in zip(a, b):
        if (x is None) != (y is None): na += 1; continue
        if x is None: continue
        d = abs(x - y) / max(abs(y), 1e-300) if rel else abs(x - y)
        m = max(m, d)
    return m, na
for c in spec["configs"]:
    a, r = app.get(c["id"]), ref.get(c["id"]); row = dict(id=c["id"], load=c["load"], A=c["A"], B=c["B"], fit=c["fit"], cov="+".join(c["cov"]), threshold_test=c["treat"], lfc=c["thr"], fdr=c["fdr"], excluded=len(c["excl"]))
    if a is None or r is None: row["outcome"] = "missing"; rows.append(row); continue
    if "exc" in a or a.get("pageErrors"): row["outcome"] = "application exception"; row["note"] = a.get("exc") or str(a.get("pageErrors")); rows.append(row); continue
    ae, re_ = "err" in a, "err" in r
    if ae and re_: row["outcome"] = "refused by both"; row["note"] = a["err"][:120] + " | R: " + r["err"][:80]; rows.append(row); continue
    if ae or re_: row["outcome"] = "refused by the application only" if ae else "refused by R only"; row["note"] = (a.get("err") or r.get("err"))[:200]; rows.append(row); continue
    row["outcome"] = "fitted by both"; row["samples"] = a["m"]; row["coefficients"] = len(a["terms"]); row["dropped_columns"] = "; ".join(a["dropped"])
    row["same_samples"] = sorted(a["samples"]) == sorted(r["samples"]) and a["m"] == r["m"]; row["same_terms"] = a["terms"] == r["terms"]; row["same_dropped"] = sorted(a["dropped"]) == sorted(r["dropped"])
    row["same_trend_type"] = a["fitType"] == r["fitType"]; row["trend"] = r["fitType"]
    ca, cr = set(a["calls"]), set(r["calls"]); row["calls_app"] = len(ca); row["calls_R"] = len(cr); row["calls_app_only"] = len(ca - cr); row["calls_R_only"] = len(cr - ca)
    row["no_p_app"], row["no_p_R"], row["no_padj_app"], row["no_padj_R"] = a["noP"], r["noP"], a["noQ"], r["noQ"]
    # genes without a count in any fitted sample: log2FC is NA in R and 0 in the application's arrays; they carry no p in either
    lf = [(x, y) for x, y in zip(a["lfc"], r["lfc"]) if y is not None]; st = [(x, y) for x, y in zip(a["stat"], r["stat"]) if y is not None]
    row["max_abs_lfc"] = max((abs(x - y) for x, y in lf), default=0.0); row["max_abs_stat"] = max((abs(x - y) for x, y in st), default=0.0)
    row["max_rel_p"], row["p_NA_mismatch"] = mx(a["p"], r["p"], True); row["max_rel_padj"], row["padj_NA_mismatch"] = mx(a["q"], r["q"], True)
    row["rel_prior_var"] = abs(a["priorVar"] - r["priorVar"]) / max(abs(r["priorVar"]), 1e-300); row["compared_genes"] = len(a["lfc"]); row["app_seconds"] = a.get("sec")
    rows.append(row)
keys = []; [keys.append(k) for r in rows for k in r if k not in keys]
with open(os.path.join(W, "comparison.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
F = [r for r in rows if r["outcome"] == "fitted by both"]; out = {}
from collections import Counter
out["configurations"] = len(rows); out["outcomes"] = dict(Counter(r["outcome"] for r in rows))
out["fitted_by_both"] = dict(n=len(F), threshold_test=sum(1 for r in F if r["threshold_test"] and r["lfc"] > 0), with_covariates=sum(1 for r in F if r["cov"]), with_dropped_columns=sum(1 for r in F if r["dropped_columns"]),
    with_excluded_samples=sum(1 for r in F if r["excluded"]), fit_all=sum(1 for r in F if r["fit"] == "all"), local_trend=sum(1 for r in F if r["trend"] != "parametric"),
    calls_identical=sum(1 for r in F if r["calls_app_only"] == 0 and r["calls_R_only"] == 0), calls_total_R=sum(r["calls_R"] for r in F), calls_app_only=sum(r["calls_app_only"] for r in F), calls_R_only=sum(r["calls_R_only"] for r in F),
    na_counts_identical=sum(1 for r in F if r["no_p_app"] == r["no_p_R"] and r["no_padj_app"] == r["no_padj_R"]), same_samples=sum(1 for r in F if r["same_samples"]), same_terms=sum(1 for r in F if r["same_terms"]), same_trend_type=sum(1 for r in F if r["same_trend_type"]),
    max_abs_lfc=max(r["max_abs_lfc"] for r in F), max_abs_stat=max(r["max_abs_stat"] for r in F), max_rel_p=max(r["max_rel_p"] for r in F), max_rel_padj=max(r["max_rel_padj"] for r in F), max_rel_prior_var=max(r["rel_prior_var"] for r in F),
    p_NA_mismatches=sum(r["p_NA_mismatch"] for r in F), padj_NA_mismatches=sum(r["padj_NA_mismatch"] for r in F), gene_comparisons=sum(r["compared_genes"] for r in F)) if F else {}
out["by_load"] = {l["name"]: dict(Counter(r["outcome"] for r in rows if r["load"] == l["name"])) for l in spec["loads"]}
json.dump(out, open(os.path.join(W, "summary.json"), "w"), indent=1); print(json.dumps(out, indent=1))
bad = [r for r in F if r["calls_app_only"] or r["calls_R_only"] or r["no_p_app"] != r["no_p_R"] or r["no_padj_app"] != r["no_padj_R"] or not r["same_terms"] or not r["same_samples"]]
for r in bad[:40]: print("DIFF", {k: r[k] for k in ("id","fit","cov","threshold_test","lfc","fdr","samples","calls_app","calls_R","calls_app_only","calls_R_only","no_p_app","no_p_R","no_padj_app","no_padj_R","same_terms","same_samples","trend","same_trend_type","max_abs_stat","max_rel_p")})
for r in rows:
    if r["outcome"] not in ("fitted by both",): print(r["outcome"].upper(), r["id"], r["cov"], r.get("note","")[:200])
