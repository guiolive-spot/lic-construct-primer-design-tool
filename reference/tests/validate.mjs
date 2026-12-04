import { tm, proteinMW, proteinPI, translate, designPrimerPair, prepExtension } from "../../js/core.js";
import { VECTORS } from "../../js/vectors.js";
import { readFileSync } from "node:fs";
const R = JSON.parse(readFileSync("/tmp/r_ref.json", "utf8"));

let maxTm = 0, maxMw = 0, fails = 0;
console.log("### Tm (JS vs R/Biopython)");
for (const t of R.tm) {
  const j = tm(t.s); const d = Math.abs(j - t.tm); maxTm = Math.max(maxTm, d);
  console.log(`  ${t.s.padEnd(28)} js=${j.toFixed(4)} r=${t.tm.toFixed(4)} d=${d.toExponential(1)}`);
}
console.log("### MW / pI (JS vs R)");
for (const m of R.mw) {
  const jmw = proteinMW(m.p), jpi = proteinPI(m.p);
  const dmw = Math.abs(jmw - m.mw); maxMw = Math.max(maxMw, dmw);
  const pilag = (jpi === m.pi) ? "ok" : `PI MISMATCH js=${jpi} r=${m.pi}`;
  if (jpi !== m.pi) fails++;
  console.log(`  ${m.p.padEnd(36)} dMW=${dmw.toExponential(1)} ${pilag}`);
}

// reproduce the assembly: same ORF, design primers, assemble each vector
const bt = {A:"GCG",E:"GAA",L:"CTG",K:"AAA",F:"TTT",D:"GAT",P:"CCG",Q:"CAG",S:"AGC",
  W:"TGG",M:"ATG",N:"AAC",H:"CAT",G:"GGC",T:"ACC",R:"CGT",Y:"TAT",I:"ATT",V:"GTG"};
const pep = "MAELKFDPQSWENKHGTYVIR".split("");
const orf = pep.map(a=>bt[a]).join("") + "TAA";
const startPos = 1, finalPos = pep.length*3;
const amplicon = orf.slice(startPos-1, finalPos);
const pp = designPrimerPair(orf, startPos, finalPos);
console.log(`### primers: fwd ${pp.forward===R.fwd?"OK":"DIFF "+pp.forward+"/"+R.fwd}  rev ${pp.reverse===R.rev?"OK":"DIFF "+pp.reverse+"/"+R.rev}`);

console.log("### assembly (JS vs R) across 15 vectors");
let asmFail = 0;
for (const a of R.asm) {
  const v = VECTORS.find(x=>x.name===a.name);
  const r = prepExtension(v, amplicon, pp.forward, pp.reverse);
  const okP = r.proteinWithTag === a.prot;
  const okN = r.proteinWithoutTag === a.notag;
  const dmw = Math.abs(r.mwWithTag - a.mw);
  const okMw = dmw < 0.01, okPi = r.piWithTag === a.pi, okLen = r.productLength === a.len;
  const good = okP && okN && okMw && okPi && okLen;
  if (!good) asmFail++;
  console.log(`  ${a.name.padEnd(16)} prot:${okP?"✓":"✗"} notag:${okN?"✓":"✗"} mw:${okMw?"✓":"✗"} pi:${okPi?"✓":"✗"} len:${okLen?"✓":"✗"}${good?"":"   <-- MISMATCH"}`);
  if(!okP) console.log(`     JS: ${r.proteinWithTag}\n     R : ${a.prot}`);
}
console.log(`\n=== SUMMARY: max|dTm|=${maxTm.toExponential(2)}  max|dMW|=${maxMw.toExponential(2)}  pI fails=${fails}  assembly mismatches=${asmFail} ===`);
process.exit((maxTm<1e-6 && maxMw<1e-2 && fails===0 && asmFail===0) ? 0 : 1);
