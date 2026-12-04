// =====================================================================
// core.js -- LIC construct & primer design: scientific engine (ES module)
// Ported 1:1 from the validated R reference (reference/R/core.R, design.R).
// Tm matches Biopython MeltingTemp.Tm_NN (DNA_NN4, saltcorr 5) exactly;
// MW matches Biopython average molecular_weight to < 0.01 Da.
// =====================================================================

const CODON = {
  TTT:"F",TTC:"F",TTA:"L",TTG:"L", CTT:"L",CTC:"L",CTA:"L",CTG:"L",
  ATT:"I",ATC:"I",ATA:"I",ATG:"M", GTT:"V",GTC:"V",GTA:"V",GTG:"V",
  TCT:"S",TCC:"S",TCA:"S",TCG:"S", CCT:"P",CCC:"P",CCA:"P",CCG:"P",
  ACT:"T",ACC:"T",ACA:"T",ACG:"T", GCT:"A",GCC:"A",GCA:"A",GCG:"A",
  TAT:"Y",TAC:"Y",TAA:"*",TAG:"*", CAT:"H",CAC:"H",CAA:"Q",CAG:"Q",
  AAT:"N",AAC:"N",AAA:"K",AAG:"K", GAT:"D",GAC:"D",GAA:"E",GAG:"E",
  TGT:"C",TGC:"C",TGA:"*",TGG:"W", CGT:"R",CGC:"R",CGA:"R",CGG:"R",
  AGT:"S",AGC:"S",AGA:"R",AGG:"R", GGT:"G",GGC:"G",GGA:"G",GGG:"G"
};
const AA3 = {F:"Phe",L:"Leu",I:"Ile",M:"Met",V:"Val",S:"Ser",P:"Pro",T:"Thr",
  A:"Ala",Y:"Tyr","*":"Ter",H:"His",Q:"Gln",N:"Asn",K:"Lys",D:"Asp",
  E:"Glu",C:"Cys",W:"Trp",R:"Arg",G:"Gly"};

export function translate(dna) {
  const s = (dna || "").toUpperCase();
  let out = "";
  for (let i = 0; i + 3 <= s.length; i += 3) out += (CODON[s.substr(i, 3)] ?? "?");
  return out;
}

export function aminoAcidList(protein) {
  return protein.split("").map((aa, i) => `${i + 1} - ${AA3[aa] ?? aa}`);
}

const COMP = { A:"T", T:"A", C:"G", G:"C", a:"t", t:"a", c:"g", g:"c", N:"N", n:"n" };
function complement(seq) { return seq.replace(/./g, c => COMP[c] ?? c); }
export function revcomp(seq) { return complement(seq).split("").reverse().join(""); }

export function gcPercent(seq) {
  const s = (seq || "").toUpperCase();
  if (!s.length) return NaN;
  const gc = (s.match(/[GC]/g) || []).length;
  return 100 * gc / s.length;
}

// ---- Nearest-neighbour Tm (SantaLucia 1998, salt correction method 5) ----
const NN = {
  "AA/TT":[-7.6,-21.3],"AT/TA":[-7.2,-20.4],"TA/AT":[-7.2,-21.3],
  "CA/GT":[-8.5,-22.7],"GT/CA":[-8.4,-22.4],"CT/GA":[-7.8,-21.0],
  "GA/CT":[-8.2,-22.2],"CG/GC":[-10.6,-27.2],"GC/CG":[-9.8,-24.4],"GG/CC":[-8.0,-19.9]
};
function reverseStr(s) { return s.split("").reverse().join(""); }

export function tm(seq, { Na = 50, dnac1 = 500, dnac2 = 25 } = {}) {
  const s = (seq || "").toUpperCase().replace(/[^ACGT]/g, "");
  const n = s.length;
  if (n < 2) return NaN;
  const comp = s.replace(/[ACGT]/g, c => ({A:"T",C:"G",G:"C",T:"A"}[c]));
  let dH = 0.2, dS = -5.7;                              // general initiation
  const nAT = [s[0], s[n - 1]].filter(b => b === "A" || b === "T").length;
  dH += 2.2 * nAT; dS += 6.9 * nAT;                     // terminal A/T
  for (let i = 0; i < n - 1; i++) {
    const key = s.substr(i, 2) + "/" + comp.substr(i, 2);
    const v = NN[key] || NN[reverseStr(key)];
    if (v) { dH += v[0]; dS += v[1]; }
  }
  const R = 1.987;
  const k = (dnac1 - dnac2 / 2) * 1e-9;
  dS += 0.368 * (n - 1) * Math.log(Na * 1e-3);          // salt correction (m.5)
  return (1000 * dH) / (dS + R * Math.log(k)) - 273.15;
}

// ---- Protein average molecular weight & pI (EMBOSS) ----
const AA_AVG = {A:89.0932,R:174.2017,N:132.1179,D:133.1027,C:121.1582,E:147.1293,
  Q:146.1445,G:75.0666,H:155.1546,I:131.1729,L:131.1729,K:146.1876,M:149.2113,
  F:165.1891,P:115.1305,S:105.0926,T:119.1197,W:204.2252,Y:181.1885,V:117.1463};
const WATER = 18.01524;

export function sanitiseProtein(p) {
  return (p || "").toUpperCase().replace(/\*.*$/, "").replace(/[^ACDEFGHIKLMNPQRSTVWY]/g, "");
}
export function proteinMW(protein) {
  const p = sanitiseProtein(protein);
  if (!p.length) return NaN;
  let sum = 0;
  for (const c of p) sum += AA_AVG[c];
  return sum - (p.length - 1) * WATER;
}

const PK = { Nterm:8.6, Cterm:3.6, C:8.5, D:3.9, E:4.1, H:6.5, K:10.8, R:12.5, Y:10.1 };
function netCharge(cnt, pH) {
  const pos = (pk, nn) => nn / (1 + Math.pow(10, pH - pk));
  const neg = (pk, nn) => nn / (1 + Math.pow(10, pk - pH));
  return (pos(PK.Nterm, 1) + pos(PK.K, cnt.K) + pos(PK.R, cnt.R) + pos(PK.H, cnt.H)) -
         (neg(PK.Cterm, 1) + neg(PK.D, cnt.D) + neg(PK.E, cnt.E) + neg(PK.C, cnt.C) + neg(PK.Y, cnt.Y));
}
export function proteinPI(protein) {
  const p = sanitiseProtein(protein);
  if (!p.length) return NaN;
  const cnt = { C:0, D:0, E:0, H:0, K:0, R:0, Y:0 };
  for (const c of p) if (c in cnt) cnt[c]++;
  let lo = 0, hi = 14;
  for (let i = 0; i < 100; i++) {
    const mid = (lo + hi) / 2;
    if (netCharge(cnt, mid) > 0) lo = mid; else hi = mid;
  }
  return Math.round(((lo + hi) / 2) * 100) / 100;
}

// ---- Primer extraction & design ----
export function extractForward(seq, start, nnt) {           // start 1-based
  start = Math.max(1, start);
  const end = Math.min(seq.length, start + nnt - 1);
  return seq.slice(start - 1, end);
}
export function extractReverse(seq, end, nnt) {             // end 1-based
  end = Math.max(1, end);
  const start = Math.max(1, end - nnt + 1);
  return revcomp(seq.slice(start - 1, end));
}
export function designPrimerPair(seq, startPos, finalPos, tmThreshold = 45, minLen = 18) {
  let nf = minLen, fwd = extractForward(seq, startPos, nf);
  while (tm(fwd) <= tmThreshold && (startPos + nf - 1) < seq.length) {
    nf++; fwd = extractForward(seq, startPos, nf);
  }
  let nr = minLen, rev = extractReverse(seq, finalPos, nr);
  while (tm(rev) <= tmThreshold && nr < finalPos) {
    nr++; rev = extractReverse(seq, finalPos, nr);
  }
  return { forward: fwd, reverse: rev };
}

// ---- Overlap merge ----
function overlapLen(five, three) {
  let ov = 0;
  const m = Math.min(five.length, three.length);
  for (let s = 1; s <= m; s++)
    if (three.slice(0, s) === five.slice(five.length - s)) ov = s;
  return ov;
}
export function mergeOverlap(five, three) {
  const pos = five.indexOf(three);
  if (pos >= 0) return five.slice(0, pos + three.length);
  const ov = overlapLen(five, three);
  return five + (ov > 0 ? three.slice(ov) : three);
}

// ---- Full construct assembly for one vector row ----
// vrow keys: fwdExt, fwdCond, revExt, revCond, v5, v3, cdsStart, nTag, cTag
export function prepExtension(vrow, amplicon, forwardPrimer, reversePrimer) {
  let fExt = (vrow.fwdExt || "").toUpperCase();
  let rExt = (vrow.revExt || "").toUpperCase();
  const v5 = (vrow.v5 || "").toUpperCase();
  const v3 = (vrow.v3 || "").toUpperCase();

  if (forwardPrimer.slice(0, 3) !== "ATG") fExt += (vrow.fwdCond || "").toUpperCase();
  if (!["TTA", "TCA", "CTA"].includes(reversePrimer.slice(0, 3)))
    rExt += (vrow.revCond || "").toUpperCase();

  const rcRext = revcomp(rExt);
  const fullAmplicon = fExt + amplicon + rcRext;
  const fiveSeq = mergeOverlap(v5, fExt);
  const threeSeq = mergeOverlap(rcRext, v3);
  const wholeCDS = fiveSeq + amplicon + threeSeq;

  const cdsStart = parseInt(vrow.cdsStart, 10);
  const translated = translate(wholeCDS.slice(cdsStart - 1));
  let finalPos = wholeCDS.length;
  const star = translated.indexOf("*");
  if (star >= 0) finalPos = (star + 1) * 3 - 1;
  const cds = wholeCDS.slice(cdsStart - 1, cdsStart + finalPos);
  const protein = translate(cds);

  const nTag = parseInt(vrow.nTag, 10), cTag = parseInt(vrow.cTag, 10);
  const proteinNoTag = protein.slice(nTag, protein.length - cTag);

  return {
    fullFPrimer: fExt + forwardPrimer, extensionF: fExt,
    fullRPrimer: rExt + reversePrimer, extensionR: rExt,
    fullAmplicon, productLength: fullAmplicon.length,
    constructCDS: cds, proteinWithTag: protein, proteinWithoutTag: proteinNoTag,
    mwWithTag: proteinMW(protein), mwWithoutTag: proteinMW(proteinNoTag),
    piWithTag: proteinPI(protein), piWithoutTag: proteinPI(proteinNoTag),
    fTm: tm(forwardPrimer), rTm: tm(reversePrimer)
  };
}
