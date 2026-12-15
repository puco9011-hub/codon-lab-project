import { ChevronLeft, ChevronRight, Download } from "lucide-react";
import { useState, type ReactNode } from "react";
import { aminoAcids, codonFields, codons, comparison, comparisonFields, designFields, distributionOfVariants, facts, forAminoAcid, formatBig, spectrumFields, variantFields, variantSpectrum, variants, weights, type ValidResult } from "./analysis";
import { BarChart } from "./BarChart";
import { saveCsv } from "./download";

const format = new Intl.NumberFormat("ko-KR");
const labels: Record<string, string> = {
  rank: "순위", dna_sequence: "DNA 서열", synonymous_count: "동의", missense_count: "미스센스", nonsense_count: "넌센스", weighted_nonsense_risk: "가중 위험", codon_usage_score: "코돈 사용 점수", total_substitutions: "총 치환",
  gene: "유전자", hgvs_c: "변이", protein_change: "단백질 변화", original_codon: "원래 코돈", new_codon: "바뀐 코돈", amino_acid: "아미노산", substitution_class: "치환 등급", substitution_weight: "가중치", original_codon_risk: "원래 위험도", min_risk_among_synonymous: "최소 위험도", safer_codon_examples: "위험이 낮은 코돈", avoidable_by_codon_choice: "회피 여부", condition: "질환", source: "출처", codon_evidence: "코돈 근거",
  codon: "코돈", nonsense_risk: "넌센스 위험도", is_min_risk_for_aa: "최소 위험도", is_min_weighted_for_aa: "최소 가중 위험", relative_frequency: "사람 사용 빈도",
  substitution: "치환", weight: "가중치", observed_variants: "보고된 건수", observed_share: "비율", description: "설명", evidence: "근거",
  item: "항목", kind: "구분", uniform_percent: "균등 모델 (%)", weighted_percent: "가중 모델 (%)", published_percent: "발표된 관측 (%)",
};

function Table<T extends object, K extends keyof T & string>({ title, fields, rows, display }: { title: string; fields: readonly K[]; rows: readonly T[]; display?: (name: K, row: T, index: number) => ReactNode }) {
  return <div className="lab-table-wrap" role="region" aria-label={title} tabIndex={0}>
    <table>
      <caption className="sr-only">{title}</caption>
      <thead><tr>{fields.map(field => <th key={field} scope="col">{labels[field] ?? field}</th>)}</tr></thead>
      <tbody>{rows.map((row, index) => <tr key={index}>{fields.map(field => {
        const value = row[field];
        return <td key={field} data-value={typeof value === "number" ? "number" : undefined}>{display?.(field, row, index) ?? (typeof value === "boolean" ? (value ? "예" : "아니요") : String(value) || "—")}</td>;
      })}</tr>)}</tbody>
    </table>
  </div>;
}

function Csv<T extends object>({ label, file, fields, rows }: { label: string; file: string; fields: readonly (keyof T & string)[]; rows: readonly T[] }) {
  return <button className="lab-button" type="button" aria-label={`${label} CSV 내려받기`} onClick={() => saveCsv(file, fields, rows)}><Download size={16} aria-hidden="true" /> {label} CSV</button>;
}

export function Results({ result }: { result: ValidResult }) {
  const triplets = result.recommendation.match(/.{3}/g) ?? [];
  return <div className="lab-results" id="results">
    <section className="lab-recommendation lab-panel" aria-labelledby="recommendation-heading">
      <div>
        <p className="lab-kicker">최적 후보</p>
        <h2 id="recommendation-heading">추천 DNA 서열</h2>
        <p className="lab-sequence" translate="no" aria-label={result.recommendation}>{triplets.slice(0, 40).map((codon, index) => <span key={index}>{codon}</span>)}{triplets.length > 40 && <span>…</span>}</p>
        <p className="lab-note">펩타이드 <code translate="no">{result.peptide.slice(0, 48)}{result.peptide.length > 48 ? "…" : ""}</code> · 1순위는 가중 위험, 2순위는 사람 코돈 사용 빈도, 3순위는 사전순이에요. 두 기준까지 같은 서열은 {formatBig(result.tiesWithUsage)}예요.</p>
      </div>
      <dl aria-live="polite">
        <div><dt>전체 후보</dt><dd>{formatBig(result.combinations)}</dd></div>
        <div><dt>최소 넌센스 치환</dt><dd>{format.format(result.minimum)}<span>건</span></dd></div>
        <div><dt>최솟값을 달성한 후보</dt><dd>{formatBig(result.ties)}</dd></div>
        <div><dt>코돈 사용 점수</dt><dd>{result.usageScore.toFixed(3)}</dd></div>
      </dl>
    </section>
    <DesignTable key={result.peptide} result={result} />
    <SpectrumPanel />
    <div className="lab-chart-grid">
      <BarChart title="후보 DNA의 넌센스 분포" xLabel="넌센스 치환 (건 / 서열)" yLabel="전체 후보 중 비율 (%)" filename="nonsense_distribution.png" data={result.distribution} />
      <BarChart title="보고된 변이의 회피 가능 건수" xLabel="위험도 0인 동의 코돈 존재 여부" yLabel="보고된 변이 (건)" filename="clinvar_avoidability.png" data={distributionOfVariants} />
    </div>
    <VariantTable />
    <CodonTable />
  </div>;
}

function SpectrumPanel() {
  return <section className="lab-panel" aria-labelledby="spectrum-heading">
    <div className="lab-panel-heading">
      <div>
        <h2 id="spectrum-heading">치환은 똑같이 일어나지 않는다</h2>
        <p>기존 모델은 코돈 하나의 단일 치환 9가지를 모두 같게 셌어요. 실제로는 메틸화된 CpG의 C가 T로 바뀌는 치환이 훨씬 빠르게 일어나요.</p>
      </div>
      <Csv label="모델 비교" file="spectrum_comparison.csv" fields={comparisonFields} rows={comparison} />
    </div>
    <dl className="lab-facts">
      <div><dt>종결이 될 수 있는 센스 코돈</dt><dd>{facts.sense_codons_reaching_stop}<span>개</span></dd></div>
      <div><dt>종결을 만드는 치환 종류</dt><dd>{facts.distinct_substitutions}<span>가지</span></dd></div>
      <div><dt>그중 CpG 전이</dt><dd>{facts.class_counts.cpg_transition}<span>가지</span></dd></div>
      <div><dt>가중 위험 1위</dt><dd>{facts.highest_weighted_codon}<span>({facts.highest_weighted_risk})</span></dd></div>
    </dl>
    <Table title="치환 등급과 가중치" fields={["substitution_class", "weight", "description"] as const} rows={weights} />
    <h3 className="lab-subheading">모델이 예측한 비율과 발표된 관측 비율</h3>
    <Table title="모델 예측과 관측 비율 비교" fields={comparisonFields} rows={comparison} />
    <p className="lab-note">예측은 유전암호표에서 가능한 치환만으로 계산한 값이라, 각 코돈이 유전체에서 얼마나 자주 쓰이는지는 아직 들어 있지 않아요. 그래서 <code>CAG&gt;TAG</code>처럼 흔한 코돈은 낮게 예측돼요. 관측값 출처는 {comparison[0].source}예요.</p>
  </section>;
}

const pageSize = 20;
function DesignTable({ result }: { result: ValidResult }) {
  const total = result.rows.length;
  const [page, setPage] = useState(0);
  const start = page * pageSize;
  const end = Math.min(start + pageSize, total);
  return <section className="lab-panel" aria-labelledby="design-heading">
    <div className="lab-panel-heading"><div><h2 id="design-heading">상위 후보 서열</h2><p>후보를 전부 만들지 않고, 점수가 낮은 쪽부터 {format.format(total)}개만 꺼냈어요.</p></div><Csv label="상위 후보" file="design_summary.csv" fields={designFields} rows={result.rows} /></div>
    <Table title="후보 DNA 치환 결과" fields={designFields} rows={result.rows.slice(start, end)} display={(field, row) => field === "dna_sequence" ? <code translate="no">{row.dna_sequence.length > 48 ? `${row.dna_sequence.slice(0, 48)}…` : row.dna_sequence}</code> : undefined} />
    <div className="lab-pagination"><p aria-live="polite">{format.format(start + 1)}–{format.format(end)}행 / 전체 {format.format(total)}행</p><button type="button" className="lab-button" disabled={page === 0} onClick={() => setPage(page - 1)}><ChevronLeft size={15} aria-hidden="true" /> 이전</button><button type="button" className="lab-button" disabled={end >= total} onClick={() => setPage(page + 1)}>다음 <ChevronRight size={15} aria-hidden="true" /></button></div>
  </section>;
}

const summaries = variants.map(variant => variant.summary);
function VariantTable() {
  const [index, setIndex] = useState(0);
  const variant = variants[index];
  const summary = variant.summary;
  return <section className="lab-panel" aria-labelledby="variant-heading">
    <div className="lab-panel-heading"><div><h2 id="variant-heading">보고된 넌센스 변이 {variants.length}건</h2><p>회피 가능 {distributionOfVariants[0].value}건, 불가 {distributionOfVariants[1].value}건이에요. 변이 기록을 입력으로 받을 뿐, 병원성을 예측하지 않아요.</p></div><Csv label="변이 분석" file="clinvar_check.csv" fields={variantFields} rows={summaries} /></div>
    <Table title={`보고된 넌센스 변이 ${variants.length}건`} fields={variantFields} rows={summaries} display={(field, row, rowIndex) => field === "hgvs_c" ? <button type="button" className="lab-row-button" aria-label={`${row.gene} ${row.hgvs_c} 상세 보기`} aria-pressed={index === rowIndex} onClick={() => setIndex(rowIndex)}>{row.hgvs_c}</button> : field === "avoidable_by_codon_choice" ? <span className={`lab-status ${row.avoidable_by_codon_choice}`}>{row.avoidable_by_codon_choice === "yes" ? "가능" : "불가"}</span> : undefined} />
    <h3 className="lab-subheading">어떤 치환이 몰려 있나</h3>
    <Table title="보고된 변이의 치환 집계" fields={spectrumFields} rows={variantSpectrum} />
    <p className="lab-note">무작위로 뽑은 표본이 아니라 직접 고른 변이들이라, 비율 자체를 사람 전체의 추정치로 읽으면 안 돼요.</p>
    <label className="lab-label" htmlFor="variant-choice">자세히 볼 변이</label>
    <select className="lab-select" id="variant-choice" value={index} onChange={event => setIndex(Number(event.target.value))}>
      {variants.map(({ summary }, rowIndex) => <option key={summary.hgvs_c} value={rowIndex}>{summary.gene} {summary.hgvs_c} · {summary.protein_change}</option>)}
    </select>
    <div className="lab-detail" aria-live="polite">
      <h3 translate="no">{summary.gene} · {summary.protein_change}</h3>
      <p>원래 코돈 <code>{summary.original_codon}</code>의 {variant.position}번째 염기를 <code>{variant.old_base}→{variant.new_base}</code>로 바꾸면 종결코돈 <code>{variant.new_codon}</code>이 돼요. 이 치환의 등급은 <strong>{summary.substitution_class}</strong>(가중치 {summary.substitution_weight})예요.</p>
      <p>{variant.no_stop_after.length ? <><code>{variant.no_stop_after.join(", ")}</code>에서는 같은 치환을 적용해도 종결코돈이 생기지 않아요.</> : "같은 치환을 적용할 수 있는 동의 코돈 중 종결을 피하는 코돈은 없어요."}</p>
      {variant.event_not_applicable.length > 0 && <p><code>{variant.event_not_applicable.join(", ")}</code>는 해당 위치의 출발 염기가 달라 기록된 치환을 적용할 수 없어요.</p>}
      <p className="lab-note">원래 코돈을 적은 근거: {summary.codon_evidence} · 출처 {summary.source}</p>
      <Table title="선택한 변이의 동의 코돈 위험도" fields={codonFields} rows={variant.risk_rows} />
      <Csv label="변이 상세" file="selected_variant_codons.csv" fields={codonFields} rows={variant.risk_rows} />
    </div>
  </section>;
}

function CodonTable() {
  const [aa, setAa] = useState(aminoAcids[0]);
  const rows = forAminoAcid(aa);
  return <section className="lab-panel" aria-labelledby="codon-heading">
    <div className="lab-panel-heading"><div><h2 id="codon-heading">아미노산별 코돈 위험도</h2><p>위험도는 단일 치환 9가지 중 종결코돈이 되는 경우의 수이고, 가중 위험은 거기에 치환 등급별 가중치를 곱한 값이에요.</p></div><Csv label="전체 코돈" file="codon_risk.csv" fields={codonFields} rows={codons} /></div>
    <label className="lab-label" htmlFor="aa-choice">아미노산 1문자 기호</label>
    <select className="lab-select" id="aa-choice" value={aa} onChange={event => setAa(event.target.value)}>{aminoAcids.map(aminoAcid => <option key={aminoAcid}>{aminoAcid}</option>)}</select>
    <Table title={`${aa}의 동의 코돈 위험도`} fields={codonFields} rows={rows} />
    <Csv label="선택한 아미노산" file="selected_amino_acid_codons.csv" fields={codonFields} rows={rows} />
    <details className="lab-all-codons"><summary>표준 센스 코돈 61개 전체 보기</summary><Table title="전체 센스 코돈 위험도" fields={codonFields} rows={codons} /></details>
  </section>;
}
