// Random configurations of the DESeq2 option: run every configuration in the application (Chromium, by Playwright).
// Usage: node run_app.js <application html> [kept]     -> work/<load>.kept.txt, work/app.jsonl
// "kept" writes only the identifiers of the genes the application keeps (the R reference fits the same genes).
const {chromium}=require(process.env.PLAYWRIGHT||"playwright"); const fs=require("fs"), path=require("path");
const W=path.join(__dirname,"work"), APP=path.resolve(process.argv[2]), keptOnly=process.argv[3]==="kept";
const spec=JSON.parse(fs.readFileSync(W+"/configs.json","utf8")), outF=W+"/app.jsonl";
const done=new Set(fs.existsSync(outF)? fs.readFileSync(outF,"utf8").split("\n").filter(Boolean).map(l=>JSON.parse(l).id) : []);
(async()=>{ const b=await chromium.launch();
  for(const L of spec.loads){
    const C=spec.configs.filter(c=>c.load===L.name&&!done.has(c.id)); if(!C.length&&!keptOnly) continue;
    const p=await b.newPage(); const errs=[]; p.on("pageerror",e=>errs.push(String(e).slice(0,200)));
    await p.goto("file://"+APP); await p.waitForFunction(()=>typeof loadFromText==="function"&&typeof computeDE==="function"); await p.waitForTimeout(300);
    const info=await p.evaluate(([M,D,fac])=>{ el("normsel").value="tmm"; el("fmode").value="fbe"; loadFromText(M,D); applyFactor(fac); GROUPTYPE="categorical"; analyzeNow(); switchTab("de");
      window.__inc0=included.slice(); const step=Math.max(1,Math.floor(nG/400)); window.__samp=[]; for(let g=0;g<nG;g+=step) window.__samp.push(g);
      return {nG, ids:IDS.slice(0,nG), groups:GROUPS.slice(), samp:window.__samp}; },
      [fs.readFileSync(`${W}/${L.name}.matrix.tsv`,"utf8"), fs.readFileSync(`${W}/${L.name}.design.tsv`,"utf8"), L.factor]);
    fs.writeFileSync(`${W}/${L.name}.kept.txt`, info.ids.join("\n")+"\n"); fs.writeFileSync(`${W}/${L.name}.load.json`, JSON.stringify({nG:info.nG, groups:info.groups, samp:info.samp}));
    if(!keptOnly) for(const c of C){ const t0=Date.now();
      let out; try{ out=await p.evaluate((c)=>{
        for(let q=0;q<nS;q++) included[q]=window.__inc0[q];
        for(const sn of c.excl){ const q=S.findIndex(x=>x.id===sn); if(q>=0) included[q]=false; }
        el("selA").value=c.A; el("selB").value=c.B; el("selFDR").value=c.fdr.toFixed(2); el("fcthr").value=String(c.thr);
        deMethod="deseq2"; DEMETHOD_SET=true; DEFIT=c.fit; DECOVSEL=c.cov.slice(); DETREAT=c.treat; deKey=""; syncTreatUI();
        const out={id:c.id}; drawDE(); const r=computeDE();
        if(r.err){ out.err=String(r.err); return out; }
        const calls=[]; let noP=0, noQ=0;
        for(let g=0;g<nG;g++){ if(r.q[g]<=c.fdr&&Math.abs(r.lfc[g])>=c.thr) calls.push(r.lfc[g]>0? g : -g-1); if(r.na[g]>=2) noP++; if(r.na[g]>=1) noQ++; }
        const pr=r.prior, G=window.__samp, a=dsqArgs(), D=dsqDesign(a.A,a.B,a.gi,a.fitGroups,a.covNames);
        Object.assign(out, {treat:r.treat||null, calls, noP, noQ, lfc:G.map(g=>r.lfc[g]), stat:G.map(g=>r.tv[g]), p:G.map(g=>r.na[g]>=2? null : r.p[g]), q:G.map(g=>r.na[g]>=1? null : r.q[g]),
          priorVar:pr.dsq.priorVar, fitType:pr.dsq.fitType, m:pr.nFit, terms:D.kept, dropped:D.dropped, kinds:pr.cov, dropNA:pr.dropNA, samples:D.Sx.map(j=>S[j].id), groupsFit:pr.groupsFit, pills:el("decounts").textContent.replace(/\s+/g," ").slice(0,120)});
        return out; }, c); }catch(e){ out={id:c.id, exc:String(e).slice(0,300)}; }
      out.sec=(Date.now()-t0)/1000; if(errs.length){ out.pageErrors=errs.splice(0); } fs.appendFileSync(outF, JSON.stringify(out)+"\n"); }
    await p.close(); }
  await b.close(); })();
