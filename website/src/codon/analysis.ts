import reference from "./reference.json";

export const defaultPeptide = reference.default_peptide;
export const variants = reference.variants;
export const codons = reference.codons;
export const codonFields = ["amino_acid", "codon", "nonsense_risk", "is_min_risk_for_aa"] as const;
export const variantFields = ["gene", "hgvs_c", "protein_change", "original_codon", "amino_acid", "original_codon_risk", "min_risk_among_synonymous", "safer_codon_examples", "avoidable_by_codon_choice", "condition", "source"] as const;
export const designFields = ["rank", "dna_sequence", "synonymous_count", "missense_count", "nonsense_count", "total_substitutions"] as const;
export type Variant = (typeof variants)[number];
export type CodonRisk = Variant["risk_rows"][number];
export type DesignRow = { rank: number; dna_sequence: string; synonymous_count: number; missense_count: number; nonsense_count: number; total_substitutions: number };

const byAminoAcid = new Map<string, (typeof codons)[number][]>();
for (const codon of codons) {
  const group = byAminoAcid.get(codon.amino_acid) ?? [];
  group.push(codon);
  byAminoAcid.set(codon.amino_acid, group);
}
export const aminoAcids = [...byAminoAcid.keys()];
export const forAminoAcid = (aa: string) => byAminoAcid.get(aa) ?? [];

export const distributionOfVariants = [
  { label: "가능", value: variants.filter(({ summary }) => summary.avoidable_by_codon_choice === "yes").length },
  { label: "불가", value: variants.filter(({ summary }) => summary.avoidable_by_codon_choice === "no").length },
];

export function analyzePeptide(text: string) {
  const chars = Array.from(text.trim());
  const fail = (error: string) => ({ ok: false as const, error });
  if (!chars.length) return fail("1번째 문자가 비어 있어요. 아미노산 기호를 2~6개 입력해 주세요.");
  if (chars.length < 2) return fail("2번째 문자가 없어요. 아미노산 기호를 2개 이상 입력해 주세요.");
  if (chars.length > 6) return fail("7번째 문자부터는 입력할 수 없어요. 6자 이하로 줄여 주세요.");

  const normalized = chars.map(char => char.toUpperCase());
  const groups = [];
  let total = 1;
  for (const [index, aa] of normalized.entries()) {
    if (aa === "*") return fail(`${index + 1}번째 문자 ‘*’는 종결 기호예요. 아미노산만 입력해 주세요.`);
    const group = byAminoAcid.get(aa);
    if (!group) return fail(`${index + 1}번째 문자 ‘${chars[index]}’는 표준 아미노산 기호가 아니에요.`);
    total *= group.length;
    groups.push(group);
  }
  if (total > 10000) return fail(`가능한 DNA가 ${total.toLocaleString("ko-KR")}개로 10,000개를 넘어요. 더 짧은 펩타이드를 입력해 주세요.`);

  // A single substitution affects one position's codon only. The reference
  // already classifies each codon's nine substitutions using Seq.translate.
  type PartialRow = { dna: string; synonymous: number; missense: number; nonsense: number };
  let candidates: PartialRow[] = [{ dna: "", synonymous: 0, missense: 0, nonsense: 0 }];
  for (const group of groups) {
    candidates = candidates.flatMap(entry => group.map(codon => ({
      dna: entry.dna + codon.codon,
      synonymous: entry.synonymous + codon.synonymous_count,
      missense: entry.missense + codon.missense_count,
      nonsense: entry.nonsense + codon.nonsense_risk,
    })));
  }
  candidates.sort((a, b) => a.nonsense - b.nonsense || (a.dna < b.dna ? -1 : a.dna > b.dna ? 1 : 0));
  const minimum = candidates[0].nonsense;
  const maximum = candidates.at(-1)!.nonsense;
  const frequencies = Array<number>(maximum - minimum + 1).fill(0);
  const rows: DesignRow[] = candidates.map((entry, index) => {
    frequencies[entry.nonsense - minimum]++;
    return { rank: index + 1, dna_sequence: entry.dna, synonymous_count: entry.synonymous,
      missense_count: entry.missense, nonsense_count: entry.nonsense, total_substitutions: chars.length * 9 };
  });
  return { ok: true as const, peptide: normalized.join(""), rows, minimum,
    recommendation: rows[0].dna_sequence, ties: frequencies[0],
    distribution: frequencies.map((value, index) => ({ label: String(minimum + index), value })) };
}

export type ValidResult = Extract<ReturnType<typeof analyzePeptide>, { ok: true }>;
