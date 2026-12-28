// DESeq2 on the published null splits (same pools, sizes and seeds as validation/freeze/CALIBRATION_FREEZE.md): two groups drawn from
// one pool of healthy or non-lesional skin, application defaults, genes at BH/independent-filtering adjusted p <= 0.05 (no fold-change
// threshold). The moderated t is run on the same session as a check against the frozen table.
const {chromium}=require('/opt/npm-tools/node_modules/playwright'); const fs=require('fs'), path=require('path');
const ROOT="/home/claude/benchside", O=__dirname+"/";
const ACC={GSE54456_normal:"GSE54456", GSE121212_CTRL:"GSE121212", GSE121212_PSOnl:"GSE121212", GSE186063_nonles:"GSE186063"};
const jobsAll=JSON.parse(fs.readFileSync(O+"null_jobs.json","utf8")).filter(j=>j.seed<10); const part=+(process.argv[2]||0), parts=+(process.argv[3]||1), lim=+(process.argv[4]||1e9), outF=O+"nullgenes_res_"+part+".jsonl";
const done=new Set(fs.existsSync(outF)? fs.readFileSync(outF,"utf8").split("\n").filter(Boolean).map(l=>{ const r=JSON.parse(l); return r.pool+"|"+r.n+"|"+r.seed; }) : []);
// small sizes first, so that an interrupted run leaves complete cells
const jobs=jobsAll.filter((j,i)=>i%parts===part&&!done.has(j.pool+"|"+j.n+"|"+j.seed)).sort((a,b)=>a.n-b.n).slice(0,lim);
const MAT={}; function mat(acc){ if(!MAT[acc]){ const L=fs.readFileSync(O+acc+".tsv","utf8").split("\n").filter(Boolean); const h=L[0].split("\t"); MAT[acc]={h, rows:L.slice(1).map(l=>l.split("\t"))}; } return MAT[acc]; }
(async()=>{ const b=await chromium.launch(); let p=null, used=0; const T0=Date.now();
  for(const j of jobs){
    if(!p||used>=25){ if(p) await p.close(); p=await b.newPage(); used=0; await p.goto('file://'+path.join(ROOT,'dist/benchside-offline.html'));
      await p.waitForFunction(()=>{ try{ return typeof useBuiltinAnno==="function" && (BMAPCACHE, true); }catch(e){ return false; } }, null, {timeout:60000}); await p.waitForTimeout(300); }
    used++; const M=mat(ACC[j.pool]), s=j.A.concat(j.B), ix=s.map(x=>M.h.indexOf(x));
    const MT=[M.h[0]].concat(s).join("\t")+"\n"+M.rows.map(r=>[r[0]].concat(ix.map(i=>r[i])).join("\t")).join("\n")+"\n";
    const DT=","+s.join(",")+"\nGrp,"+j.A.map(()=>"A").concat(j.B.map(()=>"B")).join(",")+"\n";
    const t0=Date.now(); let r;
    try{ r=await p.evaluate(([MT,DT])=>{ el("species").value="human"; useBuiltinAnno(); el("normsel").value="tmm"; el("fmode").value="fbe";
      loadFromText(MT, DT); applyFactor("Grp"); GROUPTYPE="auto"; analyzeNow(); el("selA").value="A"; el("selB").value="B"; el("selFDR").value="0.05"; el("fcthr").value="1"; DECOVSEL=[]; DETREAT=false;
      const out={nG};
      for(const m of ["mod","deseq2"]){ deMethod=m; DEMETHOD_SET=true; deKey=""; const t=Date.now(); const r=computeDE(); if(r.err){ out[m]={err:r.err}; continue; }
        const q=r.ebQ||r.q, pv=r.ebP||r.p; let nq=0,p05=0,p001=0,n=0;
        for(let g=0;g<nG;g++){ if(r.na&&r.na[g]>=2) continue; if(!isFinite(pv[g])) continue; n++; if(pv[g]<0.05) p05++; if(pv[g]<0.001) p001++; if(!(r.na&&r.na[g])&&q[g]<=0.05) nq++; }
        out[m]={fitted:deMethod, nq, f05:p05/n, f001:p001/n, n, ms:Date.now()-t};
        if(m==="deseq2"){ const cal=[]; const ab=S.map((s,i)=>i).filter(i=>included[i]); const lib=ab.map(j=>{ let t=0; for(let g=0;g<nG;g++) t+=CNT[g][j]; return t; });
          for(let g=0;g<nG;g++) if(!(r.na&&r.na[g])&&q[g]<=0.05) cal.push({id:IDS[g], gene:GENES[g].split(" (")[0], lfc:r.lfc[g], q:q[g], grp:ab.map(j=>S[j].group), cpm:ab.map((j,k)=>+(CNT[g][j]/lib[k]*1e6).toFixed(3)), cnt:ab.map(j=>CNT[g][j])});
          out.calls=cal; }
        if(m==="deseq2"&&r.prior&&r.prior.dsq){ const d=r.prior.dsq; out[m].dsq={fitType:d.fitType, nLow:d.nLow, nCook:d.nCook, replaced:d.replaced, optim:d.optim, thr:d.filterThreshold}; } }
      return out; }, [MT,DT]); }catch(e){ r={error:String(e).slice(0,300)}; await p.close().catch(()=>{}); p=null; }
    r.pool=j.pool; r.n=j.n; r.seed=j.seed; r.sec=(Date.now()-t0)/1000; fs.appendFileSync(outF, JSON.stringify(r)+"\n"); }
  console.log("part", part, "jobs", jobs.length, "sec", Math.round((Date.now()-T0)/1000)); await b.close(); })();
