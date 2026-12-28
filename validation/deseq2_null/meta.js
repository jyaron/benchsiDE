// Section 4: the published example (session GSE54456 + three comparison cohorts, REML + Hartung-Knapp, >= 3 of 4 cohorts,
// meta FDR <= 0.05, |pooled log2FC| >= 1) with the session fitted by the moderated t (as published), voom and DESeq2.
// Comparison datasets are always fitted by the moderated t (the application has no other test for them).
const {chromium}=require('/opt/npm-tools/node_modules/playwright'); const fs=require('fs'), path=require('path');
const ROOT="/home/claude/benchside", DES=ROOT+"/tests/engine/designs/", O=__dirname+"/";
const CFG={GSE83645:{factor:"Cond",A:"uninvolved",B:"psoriasis",pair:"Patient"}, GSE186063:{factor:"Type",A:"non-lesion",B:"lesion",pair:"Pair"},
  GSE54456:{factor:"Cond",A:"normal_skin",B:"Psoriasis_skin",pair:null}, GSE121212:{factor:"Group",A:"PSO_non_lesional",B:"PSO_lesional",pair:"Patient"}};
const CANON=["CCL20","CXCL8","DEFB4A","IL17A","IL23A","IL36A","IL36G","KRT16","KRT6A","KRT77","LCE3D","LCN2","PI3","S100A12","S100A7","S100A8","S100A9","SERPINB3","SERPINB4","SPRR2C"];
const methods=(process.argv[2]||"mod,voom,deseq2").split(",");
(async()=>{ const b=await chromium.launch(); const p=await b.newPage(); const errs=[]; p.on('pageerror',e=>errs.push(String(e).slice(0,300)));
  await p.goto('file://'+path.join(ROOT,'dist/benchside-offline.html'));
  await p.waitForFunction(()=>{ try{ return typeof useBuiltinAnno==="function" && (BMAPCACHE, true); }catch(e){ return false; } }, null, {timeout:60000}); await p.waitForTimeout(500);
  const s=CFG.GSE54456;
  await p.evaluate(([m,d,s])=>{ el("species").value="human"; useBuiltinAnno(); el("normsel").value="tmm"; el("fmode").value="fbe";
    loadFromText(m,d); applyFactor(s.factor); GROUPTYPE="auto"; analyzeNow(); el("selA").value=s.A; el("selB").value=s.B; el("selFDR").value="0.05"; el("fcthr").value="1";
    deMethod="mod"; DEMETHOD_SET=true; DECOVSEL=[]; deKey=""; computeDE(); el("cmpspecies").value="same"; }, [fs.readFileSync(O+"GSE54456.tsv",'utf8'), fs.readFileSync(DES+"GSE54456_design.csv",'utf8'), s]);
  for(const cn of ["GSE121212","GSE186063","GSE83645"]){ const c=CFG[cn];
    const r=await p.evaluate(([m,d,c,cn])=>{ CMPB_TXT=m; CMPB_DES=d; CMPB_NAME=cn+"_raw_counts_GRCh38.p13_NCBI"; onAddDataset(); const ds=DSETS[DSETS.length-1]; if(!ds) return {err:el("cmpinfo").innerText};
      if(ds.gfactor!==c.factor) setDsFactor(ds, c.factor); ds.selA=c.A; ds.selB=c.B; ds.covSel=c.pair?[c.pair]:[]; ds.resKey=""; refreshCmpUI(); return {n:DSETS.length, label:ds.label, nS:ds.nS}; },
      [fs.readFileSync(O+cn+".tsv",'utf8'), fs.readFileSync(DES+cn+"_design.csv",'utf8'), c, cn]); console.log("added", cn, JSON.stringify(r)); }
  const out={};
  for(const m of methods){ const t0=Date.now();
    const r=await p.evaluate(([m,CANON])=>{ deMethod=m; deKey=""; const de=computeDE(); if(de.err) return {err:de.err};
      document.querySelectorAll("#metads input.metaon").forEach(c=>{ c.checked=true; });
      el("metamethod").value="REML"; el("metahk").value="hk"; el("metamink").value="3"; el("metafdr").value="0.05"; el("metalfc").value="1"; el("metai2").value="";
      runMeta(); if(!META) return {err:el("metainfo").innerText};
      const sym=g=>GENES[g].split(" (")[0]; const sig=META.sig.map(r=>({g:sym(r.g), id:IDS[r.g], mu:r.mu, q:r.q, k:r.k}));
      const byG={}; META.rows.forEach(r=>{ byG[sym(r.g)]=r; });
      const q=de.ebQ||de.q; let up=0,dn=0; for(let g=0;g<nG;g++) if(q[g]<=0.05&&Math.abs(de.lfc[g])>=1){ if(de.lfc[g]>0) up++; else dn++; }
      return {fitted:deMethod, sessUp:up, sessDn:dn, tested:META.rows.length, k4:META.rows.filter(r=>r.k===4).length, fdr:META.rows.filter(r=>r.q<=0.05).length, sig, usePI:META.usePI, hk:METAHK, labels:META.labels,
        canon:CANON.map(c=>{ const r=byG[c]; return r? {g:c, mu:r.mu, q:r.q, k:r.k, inSig:META.sig.some(x=>x.g===r.g)} : {g:c, missing:true}; }), info:el("metainfo").innerText.slice(0,600)}; }, [m,CANON]);
    r.sec=(Date.now()-t0)/1000; out[m]=r; if(r.err){ console.log(m,"ERR",r.err); continue; }
    console.log(m, "fitted", r.fitted, r.sec.toFixed(0)+"s", "session", r.sessUp, r.sessDn, "tested", r.tested, "in all 4", r.k4, "meta FDR", r.fdr, "signature", r.sig.length, "up", r.sig.filter(x=>x.mu>0).length, "down", r.sig.filter(x=>x.mu<0).length, "canonical in signature", r.canon.filter(c=>c.inSig).length, "hk", r.hk);
    fs.writeFileSync(O+"meta_sig_"+m+".csv", "gene,id,pooled_log2FC,meta_FDR,k\n"+r.sig.map(x=>[x.g,x.id,x.mu,x.q,x.k].join(",")).join("\n")); }
  fs.writeFileSync(O+"meta_summary.json", JSON.stringify({out, errs},null,1)); console.log("ERRS", errs.length, errs.slice(0,2).join(" | ")); await b.close(); })();
