// Section 4: each cohort as the session, example settings (FDR 0.05, |log2FC| >= 1, patient/pair covariate, variance from all groups),
// fitted by the moderated t (limma-trend, the test of the published example), voom and DESeq2. Writes one CSV per cohort + summary JSON.
const {chromium}=require('/opt/npm-tools/node_modules/playwright'); const fs=require('fs'), path=require('path');
const ROOT="/home/claude/benchside", DES=ROOT+"/tests/engine/designs/", O=__dirname+"/";
const CFG={GSE83645:{factor:"Cond",A:"uninvolved",B:"psoriasis",pair:"Patient"}, GSE186063:{factor:"Type",A:"non-lesion",B:"lesion",pair:"Pair"},
  GSE54456:{factor:"Cond",A:"normal_skin",B:"Psoriasis_skin",pair:null}, GSE121212:{factor:"Group",A:"PSO_non_lesional",B:"PSO_lesional",pair:"Patient"}};
const want=(process.argv[2]||"GSE83645").split(","), methods=(process.argv[3]||"mod,voom,deseq2").split(","), defit=process.argv[4]||"all";
(async()=>{ const b=await chromium.launch();
  for(const ds of want){ const c=CFG[ds]; const p=await b.newPage(); const errs=[]; p.on('pageerror',e=>errs.push(String(e).slice(0,300)));
    await p.goto('file://'+path.join(ROOT,'dist/benchside-offline.html')); await p.waitForFunction(()=>{ try{ return typeof useBuiltinAnno==="function" && (BMAPCACHE, true); }catch(e){ return false; } }, null, {timeout:60000}); await p.waitForTimeout(500);
    const info=await p.evaluate(([m,d,c,defit])=>{ el("species").value="human"; useBuiltinAnno(); el("normsel").value="tmm"; el("fmode").value="fbe";
      loadFromText(m,d); applyFactor(c.factor); GROUPTYPE="auto"; analyzeNow();
      el("selA").value=c.A; el("selB").value=c.B; el("selFDR").value="0.05"; el("fcthr").value="1"; DEFIT=defit; el("defit").value=defit; DECOVSEL=c.pair?[c.pair]:[]; DETREAT=false;
      return {nG, nS, groups:GROUPS.map(g=>[g, S.filter((s,i)=>included[i]&&s.group===g).length]), ver:APP_VERSION}; },
      [fs.readFileSync(O+ds+".tsv",'utf8'), fs.readFileSync(DES+ds+"_design.csv",'utf8'), c, defit]);
    const res={ds, info, cfg:c, defit, m:{}}; let cols=null;
    for(const m of methods){ const t0=Date.now();
      const r=await p.evaluate(m=>{ deMethod=m; DEMETHOD_SET=true; deKey=""; const r=computeDE(); if(r.err) return {err:r.err};
        const q=r.ebQ||r.q, pv=r.ebP||r.p, tv=r.ebT||r.tv;
        return {method:deMethod, lfc:Array.from(r.lfc), p:Array.from(pv), q:Array.from(q), t:Array.from(tv), na:r.na?Array.from(r.na):null, dsq:(r.prior&&r.prior.dsq)||null, label:deMethodLabel(), ids:IDS.slice(), genes:GENES.map(g=>g.split(" (")[0]), fallback:(typeof DSQFALLBACK!=="undefined"? DSQFALLBACK : null)}; }, m);
      const sec=(Date.now()-t0)/1000; if(r.err){ res.m[m]={err:r.err, sec}; console.log(ds,m,"ERR",r.err); continue; }
      if(!cols) cols={ids:r.ids, genes:r.genes};
      let up=0,dn=0; for(let g=0;g<r.lfc.length;g++){ if(r.q[g]<=0.05&&Math.abs(r.lfc[g])>=1){ if(r.lfc[g]>0) up++; else dn++; } }
      res.m[m]={sec, up, dn, fitted:r.method, label:r.label, dsq:r.dsq, fallback:r.fallback}; cols[m]=r;
      console.log(ds, m, "fitted", r.method, sec.toFixed(1)+"s", "up", up, "down", dn, JSON.stringify(info.groups).slice(0,200)); }
    const ms=methods.filter(m=>cols&&cols[m]);
    const lines=["id,gene,"+ms.map(m=>`lfc_${m},t_${m},p_${m},q_${m}`).join(",")+(cols.deseq2? ",na_deseq2":"")];
    for(let g=0;g<cols.ids.length;g++) lines.push([cols.ids[g], '"'+cols.genes[g].replace(/"/g,"")+'"'].concat(ms.flatMap(m=>[cols[m].lfc[g], cols[m].t[g], cols[m].p[g], cols[m].q[g]]), cols.deseq2? [cols.deseq2.na? cols.deseq2.na[g] : 0] : []).join(","));
    fs.writeFileSync(O+"de_"+ds+"_"+defit+".csv", lines.join("\n")); res.errs=errs; fs.writeFileSync(O+"sum_"+ds+"_"+defit+".json", JSON.stringify(res,null,1)); await p.close(); }
  await b.close(); })();
