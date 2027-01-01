"use strict";

const find = (id) => document.getElementById(id);
const key = location.hash.slice(1);
const count = (n) => n.toLocaleString("en-US");
const plural = (n, word) => `${count(n)} ${word}${n === 1 ? "" : "s"}`;
const ROWS = 50;
const COLUMNS = [["genes", "Gene"], ["mean", "Mean reads"], ["change", "Log2 fold change"], ["shrunk", "Shrunken"], ["p", "p-value"], ["padj", "Adjusted p"]];

let study = null;    // what the server said about the files
let result = null;   // the last analysis, with the settings it was made with
let view = { sort: "padj", down: false, page: 0, rows: [] };
let opening = 0;

async function ask(path, body, headers = {}) {
  let response;
  try {
    response = await fetch(path, { method: "POST", body, headers: { "X-Key": key, ...headers } });
  } catch {
    throw new Error("The app is not running any more. Start it again from the terminal.");
  }
  if (!response.ok) throw new Error((await response.json()).problem);
  return response;
}

function complain(problem) { find("problem").textContent = problem ? problem.message : ""; }

function number(v) {
  if (v === null) return "–";
  const size = Math.abs(v);
  const text = size >= 100 ? Math.round(v).toLocaleString("en-US") : size >= 0.01 || v === 0 ? v.toFixed(size >= 10 ? 1 : 2) : v.toExponential(1);
  return text.replaceAll("-", "−");
}
const chance = (v) => (v === null ? "–" : v === 0 ? "< 1e−300" : v >= 0.001 ? v.toFixed(3) : v.toExponential(1).replaceAll("-", "−"));
const shown = { genes: String, mean: number, change: number, shrunk: number, p: chance, padj: chance };

// ---- Files

// What is on the screen: choosing the files, choosing the comparison, or the results of one.
function show(stage) {
  find("files").hidden = stage !== "files";
  find("comparison").hidden = stage === "files";
  find("preview").hidden = stage !== "comparison";
  find("results").hidden = stage !== "results";
}

async function open(path, body, headers, names) {
  const turn = ++opening;
  complain();
  find("reading").textContent = "Reading the files…";
  try {
    const answer = await (await ask(path, body, headers)).json();
    if (turn !== opening) return;
    if (!answer.columns.some((c) => canCompare(c, answer))) throw new Error("The samples file has no column that puts the samples into two or more groups.");
    study = { ...answer, title: names };
    result = null;
    setUp();
  } catch (problem) {
    if (turn === opening) complain(problem);
  } finally {
    if (turn === opening) find("reading").textContent = "";
  }
}

function pickFile() {
  const counts = find("counts").files[0], samples = find("samples").files[0];
  nameFiles();
  if (counts && samples) open("/api/files", new Blob([counts, samples]), { "X-Counts-Size": String(counts.size) }, `${counts.name} and ${samples.name}`);
}

function nameFiles() {
  for (const id of ["counts", "samples"]) {
    const file = find(id).files[0];
    find(`${id}-name`).textContent = file ? file.name : "or drop it here";
    find(id).parentNode.classList.toggle("chosen", Boolean(file));
  }
}

function forgetFiles() {
  find("counts").value = find("samples").value = "";
  nameFiles();
}

function setUp() {
  find("loaded").textContent = [`${study.title}: ${plural(study.genes, "gene")} and ${plural(study.samples.length, "sample")}.`, ...study.notes].join(" ");
  const usable = study.columns.filter((c) => canCompare(c));
  const likely = usable.find((c) => /cond|treat|group|geno|disease|status/i.test(c.name)) || usable[0];
  fill(find("column"), usable.map((c) => [c.id, c.name]), likely.id);
  pickColumn();
  show("comparison");
}

function listSamples() {
  const cell = (tag, text) => Object.assign(document.createElement(tag), { textContent: text }), column = chosenColumn();
  const group = find("group").value, reference = find("reference").value;
  document.querySelector("#preview thead tr").replaceChildren(...["Sample", "Group", "Reads", ...study.columns.filter((c) => c !== column).map((c) => c.name)].map((text) => cell("th", text)));
  document.querySelector("#preview tbody").replaceChildren(...study.samples.map((name, i) => {
    const row = document.createElement("tr"), mine = document.createElement("td"), dot = document.createElement("i"), g = column.cells[i];
    dot.className = `dot ${g === group ? "group" : g === reference ? "reference" : ""}`;
    mine.append(dot, g);
    row.append(cell("td", name), mine, cell("td", count(study.reads[i])), ...study.columns.filter((c) => c !== column).map((c) => cell("td", c.cells[i])));
    return row;
  }));
}

const groupsOf = (c) => Object.keys(c.groups);
const canCompare = (c, of = study) => c.complete && groupsOf(c).length > 1 && groupsOf(c).length < of.samples.length;
const canAdjust = (c) => c.complete && groupsOf(c).length > 1 && (c.number || canCompare(c));
const chosenColumn = () => study.columns[find("column").value];

function fill(select, options, value) {
  select.replaceChildren(...options.map(([v, text]) => new Option(text, v, false, v === value)));
}

function pickColumn() {
  const column = chosenColumn(), groups = groupsOf(column);
  const options = groups.map((g) => [g, `${g} (${column.groups[g]})`]);
  const reference = groups.find((g) => /^(ctl|ctrl|control|untreated|untrt|naive|wt|wild|normal|healthy|mock|vehicle|dmso|ref)/i.test(g)) || groups[0];
  fill(find("group"), options, groups.find((g) => g !== reference));
  fill(find("reference"), options, reference);

  const others = study.columns.filter((c) => c !== column);
  find("adjust").replaceChildren(...others.filter(canAdjust).map((c) => {
    const row = document.createElement("div"), label = document.createElement("label"), box = document.createElement("input");
    row.className = "adjust";
    Object.assign(box, { type: "checkbox", value: c.id });
    label.append(box, c.name);
    row.append(label);
    if (c.number && canCompare(c)) {
      const kind = document.createElement("select");
      kind.setAttribute("aria-label", `Treat ${c.name} as`);
      fill(kind, [["groups", "as groups"], ["number", "as a number"]], c.looks_measured ? "number" : "groups");
      row.append(kind);
    } else if (c.number) {
      row.append(Object.assign(document.createElement("span"), { className: "help", textContent: "as a number" }));
    }
    return row;
  }));
  const left = others.filter((c) => !canAdjust(c));
  find("adjust-box").hidden = !others.length;
  const why = (c) => (!c.complete ? "has missing values" : groupsOf(c).length < 2 ? "is the same in all samples" : "is different in every sample");
  find("unusable").textContent = left.slice(0, 4).map((c) => `${c.name} ${why(c)}`).join("; ")
    + (left.length ? `${left.length > 4 ? `; and ${left.length - 4} more` : ""}. ${left.length > 1 ? "They" : "It"} cannot be used.` : "");
  changed();
}

function settings() {
  const adjust = [...document.querySelectorAll("#adjust .adjust")].filter((row) => row.querySelector("input").checked).map((row) => {
    const c = study.columns[row.querySelector("input").value], kind = row.querySelector("select");
    return [c.id, kind ? kind.value === "number" : !canCompare(c)];
  });
  return {
    study: study.study, column: Number(find("column").value), group: find("group").value, reference: find("reference").value,
    adjust, alpha: Number(find("alpha").value), fold: Number(find("fold").value),
  };
}

function changed() {
  listSamples();
  if (result) find("stale").hidden = JSON.stringify(settings()) === result.made;
}

// ---- Analysis

async function run() {
  const wanted = settings(), button = find("run"), turn = opening;
  complain();
  button.disabled = true;
  button.textContent = "Running…";
  find("results").classList.add("busy");
  try {
    const answer = await (await ask("/api/run", JSON.stringify(wanted))).json();
    if (turn !== opening) return;
    result = { ...answer, ...wanted, made: JSON.stringify(wanted), files: study, columnName: study.columns[wanted.column].name };
    result.kinds = result.genes.map((_, i) => (result.padj[i] !== null && result.padj[i] < result.alpha && result.change[i] !== 0 ? (result.change[i] > 0 ? 2 : 1) : 0));
    showResult();
  } catch (problem) {
    if (turn === opening) complain(problem);
  } finally {
    button.disabled = false;
    button.textContent = "Run analysis";
    find("results").classList.remove("busy");
  }
}

function showResult() {
  const { group, reference, kinds, adjust, alpha, fold, files } = result;
  const up = kinds.filter((k) => k === 2).length, down = kinds.filter((k) => k === 1).length;
  show("results");
  find("stale").hidden = true;
  find("headline").textContent = up + down
    ? `${plural(up + down, "gene")} ${up + down === 1 ? "differs" : "differ"} between ${group} and ${reference}`
    : `No gene differs significantly between ${group} and ${reference}`;
  find("details").textContent = `Of ${plural(result.expressed, "gene")} with reads. Adjusted p-value below ${alpha}`
    + (fold > 1 ? `, for a change of more than ${fold} times` : "")
    + (adjust.length ? `, corrected for ${adjust.map(([id]) => files.columns[id].name).join(" and ")}` : "") + ".";
  find("warning").hidden = !result.outliers;
  find("warning").textContent = `${plural(result.outliers, "gene")} with an unusual count in some sample: more than the 1% at which DESeq2 warns. `
    + "Look for samples that do not fit in the PCA plot before relying on these results.";
  showVolcano(up, down);
  showPca();
  view = { sort: "padj", down: false, page: 0, rows: [] };
  find("search").value = "";
  find("only").checked = false;
  listGenes();
  find("headline").focus({ preventScroll: matchMedia("(min-width: 861px)").matches });
}

const volcano = new Scatter(find("volcano"), (i) => [
  result.genes[i], `Adjusted p-value ${chance(result.padj[i])}`, `Log2 fold change ${number(result.change[i])}`, `Mean reads ${number(result.mean[i])}`,
], choose);

function showVolcano(up, down) {
  const { genes, change, padj, kinds, alpha, group, reference } = result;
  let top = -Math.log10(alpha) * 2, side = 1;
  for (let i = 0; i < genes.length; i++) if (padj[i] !== null) { if (padj[i] > 0) top = Math.max(top, -Math.log10(padj[i])); side = Math.max(side, Math.abs(change[i])); }
  const ys = padj.map((v) => (v === null ? NaN : v > 0 ? -Math.log10(v) : top * 1.03));
  const order = genes.map((_, i) => i).filter((i) => kinds[i]).sort((a, b) => padj[a] - padj[b]);
  const legend = [[2, `Higher in ${group} (${count(up)})`], [1, `Higher in ${reference} (${count(down)})`], [0, "Not significant"]];
  volcano.show({
    xs: change, ys, kinds, names: genes, order, legend, size: 2.5, range: [-side * 1.05, side * 1.05, 0, top * 1.06], line: { at: -Math.log10(alpha), text: `cutoff ${alpha}` },
    xTitle: `Log2 fold change, ${group} / ${reference}`, yTitle: "−log10 of the adjusted p-value",
    title: `${group} compared with ${reference}`, file: `volcano_${group}_vs_${reference}`,
    label: `Volcano plot. ${legend[0][1]}, ${legend[1][1]}. The table below lists every gene. Arrow keys step through the significant genes.`,
  });
}

const pca = new Scatter(find("pca"), (i) => [
  result.files.samples[i], ...result.files.columns.filter((c) => canCompare(c)).slice(0, 4).map((c) => `${c.name}: ${c.cells[i]}`),
]);

function showPca() {
  const { points, share, problem } = result.pca, { group, reference, files, column } = result, legend = find("pca").querySelector(".legend");
  find("pca").querySelector(".canvas").hidden = find("pca").querySelector(".save").hidden = Boolean(problem);
  if (problem) { pca.show(null); legend.textContent = problem; return; }
  const cells = files.columns[column].cells, kinds = cells.map((g) => (g === group ? 2 : g === reference ? 1 : 0));
  const xs = points.map((p) => p[0]), ys = points.map((p) => p[1]), wide = Math.max(...xs) - Math.min(...xs), high = Math.max(...ys) - Math.min(...ys);
  pca.show({
    xs, ys, kinds, names: files.samples, order: xs.map((_, i) => i), size: 5, square: true,
    range: [Math.min(...xs) - wide * .08, Math.max(...xs) + wide * .08, Math.min(...ys) - high * .08, Math.max(...ys) + high * .08],
    legend: [[2, group], [1, reference], ...(kinds.includes(0) ? [[0, "Other groups"]] : [])],
    xTitle: `PC1 (${Math.round(share[0] * 100)}% of the variance)`, yTitle: `PC2 (${Math.round(share[1] * 100)}%)`,
    title: "PCA of the samples", file: "pca",
    label: `PCA plot of ${files.samples.length} samples, coloured by ${result.columnName}. Arrow keys step through the samples.`,
  });
}

// ---- Table

function listGenes() {
  const wanted = find("search").value.trim().toLowerCase(), only = find("only").checked, values = result[view.sort], sign = view.down ? -1 : 1;
  const rows = [];
  for (let i = 0; i < result.genes.length; i++) if ((!only || result.kinds[i]) && (!wanted || result.genes[i].toLowerCase().includes(wanted))) rows.push(i);
  const text = view.sort === "genes" ? new Intl.Collator("en", { numeric: true }) : null;
  rows.sort((a, b) => {
    if (text) return sign * text.compare(values[a], values[b]);
    if (values[a] === null || values[b] === null) return (values[a] === null) - (values[b] === null) || a - b;
    return sign * (values[a] - values[b]) || a - b;
  });
  view.rows = rows;
  showPage();
}

function showPage() {
  const { rows, sort, down } = view, pages = Math.max(1, Math.ceil(rows.length / ROWS));
  view.page = Math.min(Math.max(view.page, 0), pages - 1);
  const head = document.querySelector("#genes thead tr"), body = document.querySelector("#genes tbody");
  if (!head.children.length) {
    head.append(...COLUMNS.map(([name, title]) => {
      const cell = document.createElement("th"), button = document.createElement("button");
      cell.scope = "col";
      button.type = "button";
      button.addEventListener("click", () => {
        view.down = view.sort === name ? !view.down : ["mean", "change", "shrunk"].includes(name);
        view.sort = name;
        view.page = 0;
        listGenes();
      });
      button.dataset.title = title;
      cell.append(button);
      return cell;
    }));
  }
  COLUMNS.forEach(([name], k) => {
    const cell = head.children[k], button = cell.firstChild;
    button.textContent = button.dataset.title + (name === sort ? (down ? " ↓" : " ↑") : "");
    if (name === sort) cell.setAttribute("aria-sort", down ? "descending" : "ascending"); else cell.removeAttribute("aria-sort");
  });
  body.replaceChildren(...rows.slice(view.page * ROWS, (view.page + 1) * ROWS).map((i) => {
    const row = document.createElement("tr");
    row.dataset.gene = i;
    row.classList.toggle("chosen", i === volcano.chosen);
    row.append(...COLUMNS.map(([name]) => {
      const cell = document.createElement("td"), text = shown[name](result[name][i]);
      if (name !== "genes") { cell.textContent = text; return cell; }
      const button = Object.assign(document.createElement("button"), { type: "button" }), dot = document.createElement("i");
      dot.className = `dot ${KINDS[result.kinds[i]]}`;
      button.append(dot, text);
      cell.append(button);
      return cell;
    }));
    return row;
  }));
  find("shown").textContent = rows.length ? plural(rows.length, "gene") : "No genes match";
  find("page").textContent = `Page ${count(view.page + 1)} of ${count(pages)}`;
  find("previous").disabled = view.page === 0;
  find("next").disabled = view.page >= pages - 1;
  document.querySelector("#genes .scroll").scrollTop = 0;
}

// Marks a gene in the plot and goes to its row in the table.
function choose(i) {
  const box = document.querySelector("#genes .scroll"), before = box.scrollTop;
  volcano.mark(i);
  if (!view.rows.includes(i)) { find("search").value = ""; find("only").checked = false; listGenes(); }
  view.page = Math.floor(view.rows.indexOf(i) / ROWS);
  showPage();
  // Where the table scrolls on its own, moves it only if the row is out of sight.
  const row = document.querySelector("#genes tr.chosen"), head = document.querySelector("#genes thead").offsetHeight;
  const seen = row.offsetTop >= before + head && row.offsetTop + row.offsetHeight <= before + box.clientHeight;
  box.scrollTop = seen ? before : row.offsetTop - box.clientHeight / 2;
}

// ---- Events

for (const id of ["counts", "samples"]) {
  const input = find(id);
  input.addEventListener("change", pickFile);
  for (const [name, over] of [["dragenter", true], ["dragleave", false], ["drop", false]]) input.addEventListener(name, () => input.parentNode.classList.toggle("over", over));
}
// A file dropped next to the two boxes would otherwise replace this page.
for (const name of ["dragover", "drop"]) addEventListener(name, (event) => { if (event.target.type !== "file") event.preventDefault(); });
find("example").addEventListener("click", () => { forgetFiles(); open("/api/example", "", {}, "Simulated example data"); });
find("change").addEventListener("click", () => { complain(); forgetFiles(); find("keep").hidden = false; show("files"); });
find("keep").addEventListener("click", () => { opening++; complain(); find("reading").textContent = ""; show(result ? "results" : "comparison"); });
find("column").addEventListener("change", pickColumn);
find("swap").addEventListener("click", () => {
  const group = find("group").value;
  find("group").value = find("reference").value;
  find("reference").value = group;
  changed();
});
find("setup").addEventListener("change", (event) => { if (study && event.target.type !== "file") changed(); });
find("setup").addEventListener("submit", (event) => { event.preventDefault(); if (study && !find("run").disabled) run(); });
find("search").addEventListener("input", () => { view.page = 0; listGenes(); });
find("only").addEventListener("change", () => { view.page = 0; listGenes(); });
find("previous").addEventListener("click", () => { view.page--; showPage(); });
find("next").addEventListener("click", () => { view.page++; showPage(); });
document.querySelector("#genes tbody").addEventListener("click", (event) => { const row = event.target.closest("tr"); if (row) choose(Number(row.dataset.gene)); });
find("save-table").addEventListener("click", async () => {
  complain();
  try {
    saveFile(await (await ask("/api/table", JSON.stringify({ study: result.study }))).blob(), `deseq2_${result.group}_vs_${result.reference}.csv`);
  } catch (problem) { complain(problem); }
});
