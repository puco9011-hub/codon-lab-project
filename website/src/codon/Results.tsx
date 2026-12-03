import { ChevronLeft, ChevronRight, Download } from "lucide-react";
import { useState, type ReactNode } from "react";
import { aminoAcids, codonFields, codons, designFields, distributionOfVariants, forAminoAcid, variantFields, variants, type ValidResult } from "./analysis";
import { BarChart } from "./BarChart";
import { saveCsv } from "./download";

const format = new Intl.NumberFormat("ko-KR");
const labels: Record<string, string> = {
  rank: "순위", dna_sequence: "DNA 서열", synonymous_count: "동의", missense_count: "미스센스", nonsense_count: "넌센스", total_substitutions: "총 치환",
  gene: "유전자", hgvs_c: "변이", protein_change: "단백질 변화", original_codon: "원래 코돈", amino_acid: "아미노산", original_codon_risk: "원래 위험도", min_risk_among_synonymous: "최소 위험도", safer_codon_examples: "위험이 낮은 코돈", avoidable_by_codon_choice: "회피 여부", condition: "질환", source: "출처",
  codon: "코돈", nonsense_risk: "넌센스 위험도", is_min_risk_for_aa: "최소 위험도 여부",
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
        <p className="lab-sequence" translate="no" aria-label={result.recommendation}>{triplets.map((codon, index) => <span key={index}>{codon}</span>)}</p>
        <p className="lab-note">펩타이드 <code translate="no">{result.peptide}</code> · 동률인 경우 사전순 첫 서열을 추천으로 표시해요.</p>
      </div>
      <dl aria-live="polite">
        <div><dt>전체 후보</dt><dd>{format.format(result.rows.length)}<span>개</span></dd></div>
        <div><dt>최소 넌센스 치환</dt><dd>{format.format(result.minimum)}<span>건</span></dd></div>
        <div><dt>최솟값을 달성한 후보</dt><dd>{format.format(result.ties)}<span>개</span></dd></div>
      </dl>
    </section>
    <DesignTable key={result.peptide} result={result} />
    <div className="lab-chart-grid">
      <BarChart title="후보 DNA의 넌센스 분포" xLabel="넌센스 치환 (건 / 서열)" yLabel="후보 DNA (개)" filename="nonsense_distribution.png" data={result.distribution} />
      <BarChart title="ClinVar 변이 회피 건수" xLabel="위험도 0인 동의 코돈 존재 여부" yLabel="보고된 변이 (건)" filename="clinvar_avoidability.png" data={distributionOfVariants} />
    </div>
    <VariantTable />
    <CodonTable />
  </div>;
}

const pageSize = 20;
function DesignTable({ result }: { result: ValidResult }) {
  const total = result.rows.length;
  const [limit, setLimit] = useState(Math.min(pageSize, total));
  const [page, setPage] = useState(0);
  const start = page * pageSize;
  const end = Math.min(start + pageSize, limit);
  return <section className="lab-panel" aria-labelledby="design-heading">
    <div className="lab-panel-heading"><div><h2 id="design-heading">전체 치환 결과</h2><p>후보별 단일 염기 치환을 동의·미스센스·넌센스로 나눴어요.</p></div><Csv label="전체 후보" file="design_summary.csv" fields={designFields} rows={result.rows} /></div>
    <div className="lab-slider">
      <label htmlFor="top-count">표에서 볼 상위 서열 수 <strong>{format.format(limit)}개</strong></label>
      <input type="range" id="top-count" min="1" max={total} value={limit} disabled={total === 1} onChange={event => { setLimit(Number(event.target.value)); setPage(0); }} />
    </div>
    <Table title="후보 DNA 치환 결과" fields={designFields} rows={result.rows.slice(start, end)} display={(field, row) => field === "dna_sequence" ? <code translate="no">{row.dna_sequence}</code> : undefined} />
    <div className="lab-pagination"><p aria-live="polite">{format.format(start + 1)}–{format.format(end)}행 / 선택 {format.format(limit)}행</p><button type="button" className="lab-button" disabled={page === 0} onClick={() => setPage(page - 1)}><ChevronLeft size={15} aria-hidden="true" /> 이전</button><button type="button" className="lab-button" disabled={end >= limit} onClick={() => setPage(page + 1)}>다음 <ChevronRight size={15} aria-hidden="true" /></button></div>
  </section>;
}

const summaries = variants.map(variant => variant.summary);
function VariantTable() {
  const [index, setIndex] = useState(0);
  const variant = variants[index];
  const summary = variant.summary;
  return <section className="lab-panel" aria-labelledby="variant-heading">
    <div className="lab-panel-heading"><div><h2 id="variant-heading">ClinVar 변이 회피 가능성</h2><p>제공된 8건 중 회피 가능 {distributionOfVariants[0].value}건, 불가 {distributionOfVariants[1].value}건이에요.</p></div><Csv label="ClinVar 분석" file="clinvar_check.csv" fields={variantFields} rows={summaries} /></div>
    <Table title="ClinVar 넌센스 변이 8건" fields={variantFields} rows={summaries} display={(field, row, rowIndex) => field === "hgvs_c" ? <button type="button" className="lab-row-button" aria-label={`${row.gene} ${row.hgvs_c} 상세 보기`} aria-pressed={index === rowIndex} onClick={() => setIndex(rowIndex)}>{row.hgvs_c}</button> : field === "avoidable_by_codon_choice" ? <span className={`lab-status ${row.avoidable_by_codon_choice}`}>{row.avoidable_by_codon_choice === "yes" ? "가능" : "불가"}</span> : undefined} />
    <label className="lab-label" htmlFor="variant-choice">자세히 볼 변이</label>
    <select className="lab-select" id="variant-choice" value={index} onChange={event => setIndex(Number(event.target.value))}>
      {variants.map(({ summary }, rowIndex) => <option key={summary.hgvs_c} value={rowIndex}>{summary.gene} {summary.hgvs_c} · {summary.protein_change}</option>)}
    </select>
    <div className="lab-detail" aria-live="polite">
      <h3 translate="no">{summary.gene} · {summary.protein_change}</h3>
      <p>원래 코돈 <code>{summary.original_codon}</code>의 {variant.position}번째 염기를 <code>{variant.old_base}→{variant.new_base}</code>로 바꾸면 종결코돈 <code>{variant.new_codon}</code>이 돼요.</p>
      <p>{variant.no_stop_after.length ? <><code>{variant.no_stop_after.join(", ")}</code>에서는 같은 치환을 적용해도 종결코돈이 생기지 않아요.</> : "같은 치환을 적용할 수 있는 동의 코돈 중 종결을 피하는 코돈은 없어요."}</p>
      {variant.event_not_applicable.length > 0 && <p><code>{variant.event_not_applicable.join(", ")}</code>는 해당 위치의 출발 염기가 달라 기록된 치환을 적용할 수 없어요.</p>}
      <p className="lab-note">표의 ‘회피 가능’은 이 변이 하나가 아니라 가능한 단일 치환 9가지 모두에서 종결되지 않는 동의 코돈이 있다는 뜻이에요.</p>
      <Table title="선택한 변이의 동의 코돈 위험도" fields={codonFields} rows={variant.risk_rows} />
      <Csv label="변이 상세" file="selected_variant_codons.csv" fields={codonFields} rows={variant.risk_rows} />
    </div>
  </section>;
}

function CodonTable() {
  const [aa, setAa] = useState(aminoAcids[0]);
  const rows = forAminoAcid(aa);
  return <section className="lab-panel" aria-labelledby="codon-heading">
    <div className="lab-panel-heading"><div><h2 id="codon-heading">아미노산별 코돈 위험도</h2><p>위험도는 가능한 단일 치환 9가지 중 종결코돈이 되는 경우의 수예요.</p></div><Csv label="전체 코돈" file="codon_risk.csv" fields={codonFields} rows={codons} /></div>
    <label className="lab-label" htmlFor="aa-choice">아미노산 1문자 기호</label>
    <select className="lab-select" id="aa-choice" value={aa} onChange={event => setAa(event.target.value)}>{aminoAcids.map(aminoAcid => <option key={aminoAcid}>{aminoAcid}</option>)}</select>
    <Table title={`${aa}의 동의 코돈 위험도`} fields={codonFields} rows={rows} />
    <Csv label="선택한 아미노산" file="selected_amino_acid_codons.csv" fields={codonFields} rows={rows} />
    <details className="lab-all-codons"><summary>표준 센스 코돈 61개 전체 보기</summary><Table title="전체 센스 코돈 위험도" fields={codonFields} rows={codons} /></details>
  </section>;
}
