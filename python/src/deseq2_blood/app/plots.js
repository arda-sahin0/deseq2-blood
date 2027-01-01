"use strict";

// A scatter plot on a canvas, for tens of thousands of points. Every point has x, y and a kind: 0 for neither group,
// 1 for the reference group and 2 for the group compared with it.
const KINDS = ["other", "reference", "group"];
const INKS = ["surface", "ink", "ink-2", "grid", "axis", "other", "reference", "group"];
const ON_WHITE = {
  surface: "#ffffff", ink: "#191919", "ink-2": "#666666", grid: "#e7e7e7", axis: "#c2c2c2", other: "#b4b4b4", reference: "#257de0", group: "#f47230",
};

function niceTicks(low, high, wanted) {
  const rough = (high - low) / wanted, power = 10 ** Math.floor(Math.log10(rough));
  const step = power * [1, 2, 5, 10].find((m) => m * power >= rough);
  const ticks = [];
  for (let k = Math.ceil(low / step - 1e-9); k * step <= high + step * 1e-9; k++) ticks.push(Number((k * step).toPrecision(12)));
  return ticks;
}

class Scatter {
  // `describe(i)` gives the lines of the tooltip, and `choose(i)` is called when a point is clicked.
  constructor(figure, describe, choose) {
    Object.assign(this, { figure, describe, choose, data: null, near: -1, chosen: -1 });
    this.canvas = figure.querySelector("canvas");
    this.tip = figure.querySelector(".tip");
    const at = (event) => {
      const box = this.canvas.getBoundingClientRect();
      return this.nearest(event.clientX - box.left, event.clientY - box.top);
    };
    this.canvas.addEventListener("pointermove", (event) => this.point(at(event)));
    this.canvas.addEventListener("pointerleave", () => this.point(-1));
    this.canvas.addEventListener("blur", () => this.point(-1));
    this.canvas.addEventListener("click", (event) => { const i = at(event); if (i >= 0 && this.choose) this.choose(i); });
    this.canvas.addEventListener("keydown", (event) => this.key(event));
    figure.querySelector(".save").addEventListener("click", () => this.save());
    new ResizeObserver(() => this.draw()).observe(this.canvas);
    matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => this.draw());
  }

  // data: { xs, ys, kinds, names, order, range: [x0, x1, y0, y1], xTitle, yTitle, size, square, line, label, legend }
  show(data) {
    this.data = data;
    this.near = this.chosen = -1;
    this.tip.hidden = true;
    const legend = this.figure.querySelector(".legend");
    legend.replaceChildren(...(data ? data.legend : []).map(([kind, text]) => {
      const item = document.createElement("span"), dot = document.createElement("i");
      dot.className = `dot ${KINDS[kind]}`;
      item.append(dot, text);
      return item;
    }));
    if (data) this.canvas.setAttribute("aria-label", data.label);
    this.draw();
  }

  mark(i) { this.chosen = i; this.draw(); }

  point(i) {
    if (i === this.near) return;
    this.near = i;
    this.draw();
    this.tip.hidden = i < 0;
    if (i < 0) return;
    const [title, ...rest] = this.describe(i), strong = document.createElement("strong");
    strong.textContent = title;
    this.tip.replaceChildren(strong, ...rest.flatMap((text) => {
      const line = document.createElement("span");
      line.textContent = text;
      return [document.createElement("br"), line];
    }));
    const { x, y, width } = this.place(this.canvas.clientWidth, this.canvas.clientHeight);
    const px = x(this.data.xs[i]), py = y(this.data.ys[i]), box = this.tip.getBoundingClientRect();
    this.tip.style.left = `${px + 14 + box.width > width ? Math.max(0, px - 14 - box.width) : px + 14}px`;
    this.tip.style.top = `${Math.max(0, py - box.height / 2)}px`;
  }

  key(event) {
    const step = { ArrowRight: 1, ArrowDown: 1, ArrowLeft: -1, ArrowUp: -1 }[event.key], order = this.data && this.data.order;
    if (event.key === "Escape") this.point(-1);
    if (event.key === "Enter" && this.near >= 0 && this.choose) this.choose(this.near);
    if (!step || !order || !order.length) return;
    event.preventDefault();
    const now = order.indexOf(this.near);
    this.point(order[now < 0 ? 0 : (now + step + order.length) % order.length]);
  }

  nearest(px, py) {
    if (!this.data) return -1;
    const { x, y } = this.place(this.canvas.clientWidth, this.canvas.clientHeight), { xs, ys } = this.data;
    let best = -1, least = 20 * 20;
    for (let i = 0; i < xs.length; i++) {
      if (Number.isNaN(ys[i])) continue;
      const far = (x(xs[i]) - px) ** 2 + (y(ys[i]) - py) ** 2;
      if (far < least) { least = far; best = i; }
    }
    return best;
  }

  place(width, height, top = 8) {
    let [x0, x1, y0, y1] = this.data.range;
    const left = 52, right = 12, bottom = 44, w = width - left - right, h = height - top - bottom;
    if (this.data.square) {
      // One unit is as long on both axes, so that distances between samples mean something.
      const unit = Math.max((x1 - x0) / w, (y1 - y0) / h), cx = (x0 + x1) / 2, cy = (y0 + y1) / 2;
      [x0, x1, y0, y1] = [cx - unit * w / 2, cx + unit * w / 2, cy - unit * h / 2, cy + unit * h / 2];
    }
    return {
      width, left, right, top, bottom, w, h, x0, x1, y0, y1,
      x: (v) => left + (v - x0) / (x1 - x0) * w, y: (v) => top + h - (v - y0) / (y1 - y0) * h,
    };
  }

  draw() {
    const { canvas } = this, width = canvas.clientWidth, height = canvas.clientHeight, scale = devicePixelRatio || 1;
    if (!width || !height) return;
    canvas.width = Math.round(width * scale);
    canvas.height = Math.round(height * scale);
    const pen = canvas.getContext("2d"), style = getComputedStyle(document.documentElement);
    pen.scale(scale, scale);
    if (this.data) this.paint(pen, width, height, Object.fromEntries(INKS.map((name) => [name, style.getPropertyValue(`--${name}`).trim()])));
  }

  paint(pen, width, height, inks, top) {
    const { xs, ys, kinds, names, size, line, xTitle, yTitle } = this.data, p = this.place(width, height, top), { x, y } = p;
    const base = p.top + p.h;
    pen.font = "12px system-ui, -apple-system, 'Segoe UI', sans-serif";
    pen.lineWidth = 1;
    const rule = (ax, ay, bx, by, ink) => { pen.strokeStyle = ink; pen.beginPath(); pen.moveTo(ax, ay); pen.lineTo(bx, by); pen.stroke(); };
    const write = (text, tx, ty, align, baseline = "alphabetic", ink = inks["ink-2"]) => {
      Object.assign(pen, { fillStyle: ink, textAlign: align, textBaseline: baseline });
      pen.fillText(text, tx, ty);
    };
    const say = (v) => v.toLocaleString("en-US", { maximumFractionDigits: 6 }).replace("-", "−");
    for (const t of niceTicks(p.y0, p.y1, 5)) { rule(p.left, Math.round(y(t)) + .5, p.left + p.w, Math.round(y(t)) + .5, inks.grid); write(say(t), p.left - 8, y(t), "right", "middle"); }
    for (const t of niceTicks(p.x0, p.x1, Math.max(3, p.w / 80))) { rule(Math.round(x(t)) + .5, p.top, Math.round(x(t)) + .5, base, inks.grid); write(say(t), x(t), base + 16, "center"); }
    rule(p.left, base + .5, p.left + p.w, base + .5, inks.axis);
    write(xTitle, p.left + p.w / 2, height - 8, "center");
    pen.save(); pen.translate(12, p.top + p.h / 2); pen.rotate(-Math.PI / 2); write(yTitle, 0, 0, "center"); pen.restore();

    const dot = (i, radius) => { pen.beginPath(); pen.arc(x(xs[i]), y(ys[i]), radius, 0, 2 * Math.PI); };
    for (const kind of [0, 1, 2]) {
      pen.fillStyle = inks[KINDS[kind]];
      pen.globalAlpha = size < 4 ? (kind ? .75 : .5) : 1;
      for (let i = 0; i < xs.length; i++) {
        if (kinds[i] !== kind || Number.isNaN(ys[i])) continue;
        if (size >= 4) { pen.fillStyle = inks.surface; dot(i, size + 2); pen.fill(); pen.fillStyle = inks[KINDS[kind]]; }
        dot(i, size);
        pen.fill();
      }
    }
    pen.globalAlpha = 1;
    if (line) {
      pen.lineWidth = 1.5;
      pen.setLineDash([6, 4]);
      rule(p.left, y(line.at), p.left + p.w, y(line.at), inks["ink-2"]);
      pen.setLineDash([]);
      pen.font = "12px system-ui, -apple-system, 'Segoe UI', sans-serif";
      Object.assign(pen, { lineWidth: 4, strokeStyle: inks.surface, lineJoin: "round", textAlign: "right", textBaseline: "alphabetic" });
      pen.strokeText(line.text, p.left + p.w - 2, y(line.at) - 6);
      write(line.text, p.left + p.w - 2, y(line.at) - 6, "right");
    }
    for (const i of new Set([this.chosen, this.near])) {
      if (i < 0 || Number.isNaN(ys[i])) continue;
      pen.fillStyle = inks[KINDS[kinds[i]]];
      dot(i, Math.max(size, 4) + 1);
      pen.fill();
      pen.lineWidth = 2;
      pen.strokeStyle = inks.ink;
      pen.stroke();
      if (i !== this.chosen) continue;
      pen.font = "600 13px system-ui, -apple-system, 'Segoe UI', sans-serif";
      const room = x(xs[i]) + 12 + pen.measureText(names[i]).width < width, tx = x(xs[i]) + (room ? 12 : -12), ty = Math.max(p.top + 8, y(ys[i]));
      Object.assign(pen, { lineWidth: 4, strokeStyle: inks.surface, lineJoin: "round", textAlign: room ? "left" : "right", textBaseline: "middle" });
      pen.strokeText(names[i], tx, ty);
      write(names[i], tx, ty, room ? "left" : "right", "middle", inks.ink);
    }
  }

  // The plot on white with its title and legend, three times as sharp as on the screen.
  save() {
    if (!this.data) return;
    const width = 720, height = 560, canvas = document.createElement("canvas"), pen = canvas.getContext("2d"), near = this.near;
    canvas.width = width * 3;
    canvas.height = height * 3;
    pen.scale(3, 3);
    pen.fillStyle = ON_WHITE.surface;
    pen.fillRect(0, 0, width, height);
    this.near = -1;
    this.paint(pen, width, height, ON_WHITE, 64);
    this.near = near;
    Object.assign(pen, { textAlign: "left", textBaseline: "alphabetic", fillStyle: ON_WHITE.ink, font: "600 16px system-ui, -apple-system, 'Segoe UI', sans-serif" });
    pen.fillText(this.data.title, 16, 26);
    pen.font = "13px system-ui, -apple-system, 'Segoe UI', sans-serif";
    let at = 16;
    for (const [kind, text] of this.data.legend) {
      pen.fillStyle = ON_WHITE[KINDS[kind]];
      pen.beginPath(); pen.arc(at + 5, 44, 5, 0, 2 * Math.PI); pen.fill();
      pen.fillStyle = ON_WHITE["ink-2"];
      pen.fillText(text, at + 16, 48.5);
      at += pen.measureText(text).width + 36;
    }
    canvas.toBlob((blob) => saveFile(blob, `${this.data.file}.png`));
  }
}

function saveFile(blob, name) {
  const link = document.createElement("a");
  link.href = URL.createObjectURL(blob);
  link.download = name.replace(/[^\w.-]+/g, "_");
  link.click();
  setTimeout(() => URL.revokeObjectURL(link.href), 60000);
}
