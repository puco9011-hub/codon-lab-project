import { ArrowDown, CircleAlert, Dna, FlaskConical, RotateCcw } from "lucide-react";
import { useMemo, useState } from "react";
import { analyzePeptide, defaultPeptide, maxPeptideLength } from "../codon/analysis";
import { Results } from "../codon/Results";
import "../codon/site.css";

export default function Home() {
  const [peptide, setPeptide] = useState(defaultPeptide);
  const [top, setTop] = useState(20);
  const report = useMemo(() => analyzePeptide(peptide, top), [peptide, top]);
  return (
    <div className="lab-site min-h-screen bg-[#f5f5ed] text-[#152d2b]">
      <a className="lab-skip" href="#analysis">분석으로 바로 가기</a>
      <header className="border-b border-[#d8ddd1]">
        <div className="mx-auto flex min-h-16 max-w-6xl items-center gap-3 px-5 md:px-10">
          <span className="grid size-9 place-items-center rounded-lg bg-[#194e43] text-[#e9f3df]"><Dna size={19} aria-hidden="true" /></span>
          <span className="text-lg font-bold">코돈 탐구실</span>
          <span className="ml-auto hidden text-sm font-medium text-[#4d625a] sm:inline">프로그래밍기반데이터분석</span>
        </div>
      </header>
      <main className="mx-auto max-w-6xl px-5 md:px-10">
        <section className="relative my-7 overflow-hidden rounded-2xl bg-[#153b35] px-7 py-9 text-[#f3f6e9] md:my-10 md:px-12 md:py-12">
          <div className="relative z-10 max-w-xl">
            <p className="mb-4 flex items-center gap-2 text-sm font-semibold text-[#cbdfad]"><FlaskConical size={16} aria-hidden="true" /> 단일 염기 치환 실험</p>
            <h1 className="text-4xl font-bold tracking-tight text-balance md:text-6xl">코돈 선택과<br />조기 종결</h1>
            <p className="mt-5 max-w-md leading-7 text-[#e1eadd] [word-break:keep-all]">같은 펩타이드를 만드는 DNA 중, 단일 염기 치환이 종결코돈으로 바뀌는 경우가 가장 적은 서열을 찾아요. 후보를 전부 만들지 않고 자리별로 계산해서, 후보가 10<sup>100</sup>개를 넘어도 바로 끝나요.</p>
            <a className="mt-5 inline-flex min-h-11 items-center gap-2 font-semibold text-[#def1bc] underline underline-offset-4 hover:text-white" href="#analysis">분석 시작 <ArrowDown size={16} aria-hidden="true" /></a>
          </div>
          <SequenceArt />
        </section>
        <section id="analysis" className="scroll-mt-5 rounded-xl border border-[#d8ddd1] bg-[#fffff9] p-5 md:p-7" aria-labelledby="analysis-heading">
          <h2 id="analysis-heading" className="text-2xl font-bold">펩타이드 분석</h2>
          <label className="mt-5 block text-sm font-semibold" htmlFor="peptide">펩타이드 (2~{maxPeptideLength.toLocaleString("ko-KR")}자)</label>
          <div className="mt-2 flex flex-wrap gap-2">
            <input id="peptide" name="peptide" className="min-h-12 min-w-0 flex-1 rounded-lg border border-[#aab9ac] bg-[#f8faf4] px-3 font-mono text-lg font-semibold" value={peptide} onChange={event => setPeptide(event.target.value)} autoComplete="off" spellCheck={false} aria-invalid={!report.ok} aria-describedby={report.ok ? "peptide-hint" : "peptide-error peptide-hint"} />
            <label className="sr-only" htmlFor="top-count">표에 볼 상위 서열 수</label>
            <input id="top-count" type="number" min={1} max={200} step={5} value={top} onChange={event => setTop(Math.max(1, Math.min(200, Number(event.target.value) || 1)))} className="min-h-12 w-28 rounded-lg border border-[#aab9ac] bg-[#f8faf4] px-3 text-lg font-semibold" aria-label="표에 볼 상위 서열 수" />
            <button type="button" className="lab-button" onClick={() => { setPeptide(defaultPeptide); setTop(20); }}><RotateCcw size={15} aria-hidden="true" /> 기본값</button>
          </div>
          <p className="mt-2 text-sm text-[#4d625a]" id="peptide-hint">표준 아미노산 1문자 기호를 입력하면 결과가 갱신돼요. 옆 칸은 표에 보여 줄 상위 서열 수예요.</p>
          {!report.ok && <p className="lab-error" role="alert" id="peptide-error"><CircleAlert size={18} aria-hidden="true" /> {report.error}</p>}
        </section>
        {report.ok && <Results result={report} />}
        <aside className="lab-method" aria-labelledby="method-heading">
          <h2 id="method-heading">가정과 한계</h2>
          <div><p>표준 유전암호표를 사용하고, 한 번에 한 염기만 바뀐다고 가정해요. 치환마다 일어나기 쉬운 정도가 다르다는 점은 세 등급의 가중치로만 반영하고, 각 코돈이 유전체에서 얼마나 자주 쓰이는지는 위험 계산에 넣지 않았어요. 발현과 스플라이싱은 고려하지 않아요.</p><p>보고된 변이의 분류를 입력으로 받아 코돈 선택에 관한 가정만 계산해요. 병원성이나 환자별 위험을 예측하지 않아요. 입력은 브라우저 밖으로 보내거나 저장하지 않아요.</p></div>
        </aside>
      </main>
      <footer className="lab-footer"><Dna size={17} aria-hidden="true" /> 코돈 탐구실 <span>프로그래밍기반데이터분석 과제의 공유용 웹사이트</span></footer>
    </div>
  );
}

function SequenceArt() {
  const motifs = ["ATG", "GCC", "GGC", "AGG", "CTG"];
  return (
    <svg viewBox="0 0 420 294" className="pointer-events-none absolute -right-2 top-1/2 hidden w-[42%] -translate-y-1/2 opacity-95 lg:block" aria-hidden="true">
      <defs><pattern id="sequence-grid" width="20" height="20" patternUnits="userSpaceOnUse"><path d="M 20 0 L 0 0 0 20" fill="none" stroke="#acc4ae" strokeOpacity=".23" /></pattern></defs>
      <rect x="0" y="0" width="420" height="294" fill="url(#sequence-grid)" />
      <g transform="translate(35 40) rotate(-11 166 105)">
        <path d="M8 60 H330 M8 149 H330" stroke="#a6c6a4" strokeWidth="1" strokeDasharray="3 5" />
        {motifs.map((block, i) => <g key={block} transform={`translate(${10 + i * 64} 0)`}><rect y="73" width="56" height="61" rx="6" fill={i === 2 ? "#d8ecac" : "#25534b"} stroke={i === 2 ? "#d8ecac" : "#72978b"} /><text x="28" y="110" textAnchor="middle" fill={i === 2 ? "#1d453a" : "#d9ebdd"} fontSize="16" fontWeight="700" fontFamily="monospace">{block}</text><text x="28" y="51" textAnchor="middle" fill="#b8d3bc" fontSize="10" fontFamily="monospace">0{i + 1}</text></g>)}
        <path d="M166 71 V28 H211" fill="none" stroke="#d7ebaf" /><circle cx="211" cy="28" r="3" fill="#d7ebaf" />
        <path d="M166 136 V180 H124" fill="none" stroke="#d7ebaf" /><circle cx="124" cy="180" r="3" fill="#d7ebaf" />
      </g>
    </svg>
  );
}
