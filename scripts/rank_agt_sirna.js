const cds = `
ATGGCTCCTGCCGGTGTGAGCCTGAGGGCCACCATCCTCTGCCTCCTGGCCTGGGCTGGC
CTGGCTGCAGGTGACCGGGTGTACATACACCCCTTCCACCTCGTCATCCACAATGAGAGT
ACCTGTGAGCAGCTGGCAAAGGCCAATGCCGGGAAGCCCAAAGACCCCACCTTCATACCT
GCTCCAATTCAGGCCAAGACATCCCCTGTGGATGAAAAGGCCCTACAGGACCAGCTGGTG
CTAGTCGCTGCAAAACTTGACACCGAAGACAAGTTGAGGGCCGCAATGGTCGGGATGCTG
GCCAACTTCTTGGGCTTCCGTATATATGGCATGCACAGTGAGCTATGGGGCGTGGTCCAT
GGGGCCACCGTCCTCTCCCCAACGGCTGTCTTTGGCACCCTGGCCTCTCTCTATCTGGGA
GCCTTGGACCACACAGCTGACAGGCTACAGGCAATCCTGGGTGTTCCTTGGAAGGACAAG
AACTGCACCTCCCGGCTGGATGCGCACAAGGTCCTGTCTGCCCTGCAGGCTGTACAGGGC
CTGCTAGTGGCCCAGGGCAGGGCTGATAGCCAGGCCCAGCTGCTGCTGTCCACGGTGGTG
GGCGTGTTCACAGCCCCAGGCCTGCACCTGAAGCAGCCGTTTGTGCAGGGCCTGGCTCTC
TATACCCCTGTGGTCCTCCCACGCTCTCTGGACTTCACAGAACTGGATGTTGCTGCTGAG
AAGATTGACAGGTTCATGCAGGCTGTGACAGGATGGAAGACTGGCTGCTCCCTGATGGGA
GCCAGTGTGGACAGCACCCTGGCTTTCAACACCTACGTCCACTTCCAAGGGAAGATGAAG
GGCTTCTCCCTGCTGGCCGAGCCCCAGGAGTTCTGGGTGGACAACAGCACCTCAGTGTCT
GTTCCCATGCTCTCTGGCATGGGCACCTTCCAGCACTGGAGTGACATCCAGGACAACTTC
TCGGTGACTCAAGTGCCCTTCACTGAGAGCGCCTGCCTGCTGCTGATCCAGCCTCACTAT
GCCTCTGACCTGGACAAGGTGGAGGGTCTCACTTTCCAGCAAAACTCCCTCAACTGGATG
AAGAAACTATCTCCCCGGACCATCCACCTGACCATGCCCCAACTGGTGCTGCAAGGATCT
TATGACCTGCAGGACCTGCTCGCCCAGGCTGAGCTGCCCGCCATTCTGCACACCGAGCTG
AACCTGCAAAAATTGAGCAATGACCGCATCAGGGTGGGGGAGGTGCTGAACAGCATTTTT
TTTGAGCTTGAAGCGGATGAGAGAGAGCCCACAGAGTCTACCCAACAGCTTAACAAGCCT
GAGGTCTTGGAGGTGACCCTGAACCGCCCATTCCTGTTTGCTGTGTATGATCAAAGCGCC
ACTGCCCTGCACTTCCTGGGCCGCGTGGCCAACCCGCTGAGCACAGCATGA
`.replace(/\s+/g, "");

const cdsStartInTranscript = 68;
const comp = { A: "U", T: "A", G: "C", C: "G" };

function dnaToRna(seq) {
  return seq.replace(/T/g, "U");
}

function guideRna(targetDna) {
  return targetDna
    .split("")
    .reverse()
    .map((base) => comp[base])
    .join("");
}

function gcFraction(seq) {
  return (seq.match(/[GC]/g) || []).length / seq.length;
}

function hasHomopolymerRun(seq) {
  return /(AAAA|TTTT|GGGG|CCCC)/.test(seq);
}

function countBases(seq, bases) {
  return seq.split("").filter((base) => bases.includes(base)).length;
}

function positionalRules(target) {
  return [
    "AT".includes(target[2]),
    target[9] === "T",
    "AT".includes(target[18]),
    target[18] !== "G",
    target[12] !== "G",
  ];
}

function scoreTarget(target) {
  const gc = gcFraction(target) * 100;
  let score = 0;

  score += Math.max(0, 30 - Math.abs(gc - 40) * 1.8);
  if (gc >= 30 && gc <= 52) score += 18;
  if (!hasHomopolymerRun(target)) score += 10;

  const rules = positionalRules(target);
  if (rules[0]) score += 6;
  if (rules[1]) score += 8;
  if (rules[2]) score += 8;
  if (rules[3]) score += 4;
  if (rules[4]) score += 4;

  score += Math.min(10, countBases(target.slice(14, 19), "AT") * 2.5);
  score += countBases(target.slice(18, 21), "AT") * 3;
  score += countBases(target.slice(0, 3), "GC") * 2;

  for (const motif of ["TGTC", "GTGT", "GTCCTTCAA", "TGTGT"]) {
    if (target.includes(motif)) score -= 6;
  }

  if (gc < 28 || gc > 55) score -= 20;
  if (hasHomopolymerRun(target)) score -= 15;

  return Math.max(0, Math.min(100, score));
}

function asymmetry(target) {
  const target5Gc = countBases(target.slice(0, 3), "GC");
  const target3Au = countBases(target.slice(18, 21), "AT");

  if (target5Gc >= 1 && target3Au >= 2) return "Favorable";
  if (target3Au >= 2) return "Moderate";
  return "Weak";
}

const candidates = [];
for (let i = 0; i <= cds.length - 21; i += 1) {
  const target = cds.slice(i, i + 21);
  const gc = gcFraction(target) * 100;

  if (gc < 30 || gc > 52) continue;
  if (hasHomopolymerRun(target)) continue;
  if (i < 50 || i > cds.length - 75) continue;

  const rules = positionalRules(target);
  candidates.push({
    score: Number(scoreTarget(target).toFixed(1)),
    cds_position: i + 1,
    transcript_position: cdsStartInTranscript + i,
    gc_percent: Number(gc.toFixed(1)),
    target_dna: target,
    sense_passenger_rna: dnaToRna(target),
    antisense_guide_rna: guideRna(target),
    homopolymer_run: hasHomopolymerRun(target) ? "Yes" : "No",
    positional_rules_passed: `${rules.filter(Boolean).length}/5`,
    au_15_19: countBases(target.slice(14, 19), "AT"),
    target5_gc_1_3: `${countBases(target.slice(0, 3), "GC")}/3`,
    target3_au_19_21: `${countBases(target.slice(18, 21), "AT")}/3`,
    asymmetry: asymmetry(target),
  });
}

candidates.sort(
  (a, b) =>
    b.score - a.score ||
    Math.abs(a.gc_percent - 40) - Math.abs(b.gc_percent - 40) ||
    a.cds_position - b.cds_position,
);

const picks = [];
for (const candidate of candidates) {
  if (picks.every((pick) => Math.abs(pick.cds_position - candidate.cds_position) >= 10)) {
    picks.push(candidate);
  }
  if (picks.length === 10) break;
}

console.table(picks.map((candidate, index) => ({ rank: index + 1, ...candidate })));

