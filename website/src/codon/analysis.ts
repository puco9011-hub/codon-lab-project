import reference from "./reference.json";

export const defaultPeptide = reference.default_peptide;
export const variants = reference.variants;
export const variantSpectrum = reference.variant_spectrum;
export const comparison = reference.comparison;
export const weights = reference.weights;
export const facts = reference.facts;
export const codons = reference.codons;
export const maxPeptideLength = 2000;

export const codonFields = ["amino_acid", "codon", "nonsense_risk", "weighted_nonsense_risk", "relative_frequency", "is_min_risk_for_aa", "is_min_weighted_for_aa"] as const;
export const variantFields = ["gene", "hgvs_c", "protein_change", "original_codon", "new_codon", "amino_acid", "substitution_class", "substitution_weight", "original_codon_risk", "min_risk_among_synonymous", "safer_codon_examples", "avoidable_by_codon_choice", "condition", "source"] as const;
export const designFields = ["rank", "dna_sequence", "synonymous_count", "missense_count", "nonsense_count", "weighted_nonsense_risk", "codon_usage_score", "total_substitutions"] as const;
export const spectrumFields = ["substitution", "amino_acid", "substitution_class", "weight", "observed_variants", "observed_share"] as const;
export const comparisonFields = ["item", "kind", "uniform_percent", "weighted_percent", "published_percent"] as const;

export type Variant = (typeof variants)[number];
export type CodonRisk = (typeof codons)[number];
export type DesignRow = {
  rank: number; dna_sequence: string; synonymous_count: number; missense_count: number;
  nonsense_count: number; weighted_nonsense_risk: number; codon_usage_score: number;
  total_substitutions: number;
};

const byAminoAcid = new Map<string, CodonRisk[]>();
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

/** 아주 큰 수는 자릿수가 쉽게 100자리를 넘으므로, 길면 지수 표기로 줄인다. */
export function formatBig(value: bigint) {
  const text = value.toString();
  if (text.length <= 15) return `${new Intl.NumberFormat("ko-KR").format(value)}개`;
  const mantissa = `${text[0]}.${text.slice(1, 4)}`;
  return `${mantissa}e+${text.length - 1}개 (${text.length}자리)`;
}

/** 작은 이진 힙. 상위 후보를 점수 순서대로 꺼낼 때만 쓴다. */
class Heap<T> {
  private items: T[] = [];
  constructor(private readonly before: (a: T, b: T) => boolean) {}
  get size() { return this.items.length; }
  push(item: T) {
    const items = this.items;
    items.push(item);
    let index = items.length - 1;
    while (index > 0) {
      const parent = (index - 1) >> 1;
      if (!this.before(items[index], items[parent])) break;
      [items[index], items[parent]] = [items[parent], items[index]];
      index = parent;
    }
  }
  pop() {
    const items = this.items;
    const top = items[0];
    const last = items.pop()!;
    if (items.length) {
      items[0] = last;
      let index = 0;
      for (;;) {
        const left = index * 2 + 1;
        const right = left + 1;
        let best = index;
        if (left < items.length && this.before(items[left], items[best])) best = left;
        if (right < items.length && this.before(items[right], items[best])) best = right;
        if (best === index) break;
        [items[index], items[best]] = [items[best], items[index]];
        index = best;
      }
    }
    return top;
  }
}

type Option = CodonRisk & { penalty: number; cost: number };

const fail = (error: string) => ({ ok: false as const, error });

export function analyzePeptide(text: string, top = 20) {
  const chars = Array.from(text.trim());
  if (!chars.length) return fail("1번째 문자가 비어 있어요. 아미노산 기호를 2개 이상 입력해 주세요.");
  if (chars.length < 2) return fail("2번째 문자가 없어요. 아미노산 기호를 2개 이상 입력해 주세요.");
  if (chars.length > maxPeptideLength) return fail(`${maxPeptideLength + 1}번째 문자부터는 입력할 수 없어요. ${maxPeptideLength.toLocaleString("ko-KR")}자 이하로 줄여 주세요.`);

  const normalized = chars.map(char => char.toUpperCase());
  const groups: CodonRisk[][] = [];
  for (const [index, aa] of normalized.entries()) {
    if (aa === "*") return fail(`${index + 1}번째 문자 ‘*’는 종결 기호예요. 아미노산만 입력해 주세요.`);
    const group = byAminoAcid.get(aa);
    if (!group) return fail(`${index + 1}번째 문자 ‘${chars[index]}’는 표준 아미노산 기호가 아니에요.`);
    groups.push(group);
  }

  // 단일 치환은 그 염기가 속한 코돈 하나만 바꾼다. 그래서 서열의 값은 자리별 값의
  // 합이고, 후보를 전부 만들지 않아도 최솟값·동률·분포를 그대로 구할 수 있다.
  const worstPenalty = Math.max(...codons.map(codon => -Math.log(codon.relative_frequency)));
  const scale = normalized.length * worstPenalty + 1;
  const options: Option[][] = groups.map(group => group
    .map(codon => {
      const penalty = -Math.log(codon.relative_frequency);
      return { ...codon, penalty, cost: codon.weighted_nonsense_risk * scale + penalty };
    })
    .sort((a, b) => a.cost - b.cost || (a.codon < b.codon ? -1 : 1)));

  // 후보 수와 최소 위험 동률 수는 자릿수가 커질 수 있으므로 BigInt로 센다.
  let combinations = 1n;
  let ties = 1n;
  let tiesWithUsage = 1n;
  let distribution = new Map<number, bigint>([[0, 1n]]);
  for (const entries of options) {
    combinations *= BigInt(entries.length);
    const leastRisk = Math.min(...entries.map(entry => entry.nonsense_risk));
    ties *= BigInt(entries.filter(entry => entry.nonsense_risk === leastRisk).length);
    tiesWithUsage *= BigInt(entries.filter(entry => Math.abs(entry.cost - entries[0].cost) < 1e-9).length);
    const next = new Map<number, bigint>();
    for (const [carried, ways] of distribution) {
      for (const entry of entries) {
        const key = carried + entry.nonsense_risk;
        next.set(key, (next.get(key) ?? 0n) + ways);
      }
    }
    distribution = next;
  }

  // 자리마다 코돈을 점수순으로 정렬해 두면, 전체 점수가 작은 조합은 '가장 좋은
  // 조합에서 한 자리씩 한 칸 물러난 것'들 사이에만 있다. 그래서 상위 몇 개만 꺼낼 수 있다.
  const limit = Math.max(1, Math.min(top, Number(combinations > 1000n ? 1000n : combinations)));
  const start = options.map(() => 0);
  const heap = new Heap<{ cost: number; indices: number[] }>((a, b) => a.cost < b.cost);
  heap.push({ cost: options.reduce((sum, entries) => sum + entries[0].cost, 0), indices: start });
  const seen = new Set<string>([start.join(",")]);
  const rows: DesignRow[] = [];
  while (heap.size && rows.length < limit) {
    const { cost, indices } = heap.pop();
    const chosen = indices.map((index, position) => options[position][index]);
    rows.push({
      rank: rows.length + 1,
      dna_sequence: chosen.map(entry => entry.codon).join(""),
      synonymous_count: chosen.reduce((sum, entry) => sum + entry.synonymous_count, 0),
      missense_count: chosen.reduce((sum, entry) => sum + entry.missense_count, 0),
      nonsense_count: chosen.reduce((sum, entry) => sum + entry.nonsense_risk, 0),
      weighted_nonsense_risk: chosen.reduce((sum, entry) => sum + entry.weighted_nonsense_risk, 0),
      codon_usage_score: Number(Math.exp(chosen.reduce((sum, entry) => sum + Math.log(entry.relative_frequency), 0) / chosen.length).toFixed(4)),
      total_substitutions: chosen.length * 9,
    });
    for (const [position, index] of indices.entries()) {
      if (index + 1 >= options[position].length) continue;
      const next = indices.slice();
      next[position] = index + 1;
      const key = next.join(",");
      if (seen.has(key)) continue;
      seen.add(key);
      heap.push({ cost: cost + options[position][index + 1].cost - options[position][index].cost, indices: next });
    }
  }

  const minimum = Math.min(...distribution.keys());
  const maximum = Math.max(...distribution.keys());
  return {
    ok: true as const,
    peptide: normalized.join(""),
    rows,
    combinations,
    minimum,
    minimumWeighted: rows[0].weighted_nonsense_risk,
    recommendation: rows[0].dna_sequence,
    usageScore: rows[0].codon_usage_score,
    ties,
    tiesWithUsage,
    // 후보 수는 길이가 길면 자릿수가 너무 커져 숫자로 바꿀 수 없다. 비율로 보여 준다.
    distribution: Array.from({ length: maximum - minimum + 1 }, (_, index) => ({
      label: String(minimum + index),
      value: Number(((distribution.get(minimum + index) ?? 0n) * 10000n) / combinations) / 100,
    })),
  };
}

export type ValidResult = Extract<ReturnType<typeof analyzePeptide>, { ok: true }>;
