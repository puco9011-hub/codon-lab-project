function saveFile(blob: Blob, file: string) {
  const url = URL.createObjectURL(blob);
  const link = document.createElement("a");
  link.href = url;
  link.download = file;
  document.body.append(link);
  link.click();
  link.remove();
  window.setTimeout(() => URL.revokeObjectURL(url), 1000);
}

export function saveCsv<T extends object>(file: string, fields: readonly (keyof T & string)[], rows: readonly T[]) {
  const encode = (value: unknown) => {
    const text = typeof value === "boolean" ? (value ? "True" : "False") : String(value);
    return /[",\r\n]/.test(text) ? `"${text.replaceAll('"', '""')}"` : text;
  };
  const lines = [fields.join(","), ...rows.map(row => fields.map(field => encode(row[field])).join(","))];
  saveFile(new Blob([lines.join("\r\n"), "\r\n"], { type: "text/csv;charset=utf-8" }), file);
}

export async function saveChart(svg: SVGSVGElement, file: string) {
  const source = new XMLSerializer().serializeToString(svg);
  const url = URL.createObjectURL(new Blob([source], { type: "image/svg+xml;charset=utf-8" }));
  try {
    const image = new Image();
    image.src = url;
    await image.decode();
    const canvas = document.createElement("canvas");
    canvas.width = svg.viewBox.baseVal.width * 2;
    canvas.height = svg.viewBox.baseVal.height * 2;
    const context = canvas.getContext("2d");
    if (!context) throw new Error("Canvas unavailable");
    context.drawImage(image, 0, 0, canvas.width, canvas.height);
    const png = await new Promise<Blob | null>(resolve => canvas.toBlob(resolve, "image/png"));
    if (!png) throw new Error("PNG unavailable");
    saveFile(png, file);
  } finally {
    URL.revokeObjectURL(url);
  }
}
