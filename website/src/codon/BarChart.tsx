import { Download } from "lucide-react";
import { useId, useRef, useState } from "react";
import { saveChart } from "./download";

type Props = { title: string; xLabel: string; yLabel: string; filename: string; data: readonly { label: string; value: number }[] };
const format = new Intl.NumberFormat("ko-KR");

export function BarChart({ title, xLabel, yLabel, filename, data }: Props) {
  const titleId = useId();
  const descriptionId = useId();
  const svg = useRef<SVGSVGElement>(null);
  const [error, setError] = useState(false);
  const max = Math.max(1, ...data.map(point => point.value));
  const step = Math.max(1, Math.ceil(max / 4));
  const top = Math.ceil(max / step) * step;
  const ticks = Array.from({ length: top / step + 1 }, (_, index) => index * step);
  const slot = 392 / data.length;
  const height = (value: number) => (value / top) * 139;
  return (
    <figure className="lab-panel lab-figure">
      <figcaption><h3>{title}</h3></figcaption>
      <svg ref={svg} xmlns="http://www.w3.org/2000/svg" viewBox="0 0 460 245" role="img" aria-labelledby={`${titleId} ${descriptionId}`}>
        <title id={titleId}>{title}</title>
        <desc id={descriptionId}>{data.map(point => `${point.label}: ${point.value}`).join(", ")}</desc>
        <rect width="460" height="245" fill="#fffffa" rx="8" />
        <g fill="#344d45" fontFamily="Pretendard, 'Apple SD Gothic Neo', 'Malgun Gothic', 'Noto Sans CJK KR', sans-serif" fontSize="12">
          <text x="52" y="23" fontSize="14" fontWeight="700">{title}</text>
          <text x="52" y="44">{yLabel}</text>
          {ticks.map(tick => <g key={tick}><line x1="52" x2="444" y1={194 - height(tick)} y2={194 - height(tick)} stroke="#d4e0d3" /><text x="45" y={198 - height(tick)} textAnchor="end">{format.format(tick)}</text></g>)}
          {data.map(({ label, value }, index) => {
            const x = 52 + (index + 0.5) * slot;
            const width = Math.min(slot * 0.66, 99);
            return <g key={label}>
              <rect x={x - width / 2} y={194 - height(value)} width={width} height={height(value)} rx="2.5" fill={index === 0 ? "#236b54" : "#90ac82"} />
              <text x={x} y={187 - height(value)} textAnchor="middle" fontWeight="700">{format.format(value)}</text>
              <text x={x} y="211" textAnchor="middle">{label}</text>
            </g>;
          })}
          <text x="248" y="233" textAnchor="middle" fontWeight="600">{xLabel}</text>
        </g>
      </svg>
      <button className="lab-button" type="button" aria-label={`${title} PNG 내려받기`} onClick={async () => {
        if (!svg.current) return;
        setError(false);
        try { await saveChart(svg.current, filename); } catch { setError(true); }
      }}><Download size={16} aria-hidden="true" /> PNG 내려받기</button>
      {error && <p className="lab-error" role="alert">그래프를 저장하지 못했어요. 다시 시도해 주세요.</p>}
    </figure>
  );
}
