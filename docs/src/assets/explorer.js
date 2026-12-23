// Table explorer of the "Manipulation" page.
// Reads assets/tables.json (written by docs/generate_data_pages.jl) and the CSV files
// copied under data/, joins them on entry_id / protein_id, filters them and lets the
// user download the result. Loaded on every page; does nothing without #idr-explorer.
(function () {
  "use strict";

  // Site root, from the address of this script: <root>/assets/explorer.js
  const SCRIPT = document.currentScript ? document.currentScript.src : "";
  const ROOT = SCRIPT.replace(/assets\/explorer\.js(\?.*)?$/, "");

  const LEVELS = [
    { id: "protein", label: "Proteins", file: "data/dataset/cluster_dataset_labels.csv.gz",
      help: "one row per protein, with its cluster and split" },
    { id: "entry", label: "Entries", file: "data/dataset/dataset_final_labels.csv.gz",
      help: "one row per entry (canonical or mutation), with the aggregated label vectors" },
    { id: "residue", label: "Residues", file: "data/dataset/dataset_final_labels_residues.csv.gz",
      help: "one row per residue of each entry (2.2 million rows, ~8 MB to load)" },
  ];
  const PROTEINS_FILE = "data/dataset/cluster_dataset_labels.csv.gz"; // used for the filters
  const SPLITS = ["training", "validation", "testing"];
  const PAGE_SIZE = 25;
  const MAX_ROWS = 5e6;

  let TABLES = [];                       // content of tables.json
  const cache = new Map();               // path -> Promise<{header, rows, index}>
  const state = {
    level: "entry",
    added: new Set(),                    // paths of the joined tables
    columns: new Map(),                  // path -> Set of selected column names
    result: null,                        // { header, rows }
    view: [], page: 0, sort: null,
  };

  // ------------------------------------------------------------ helpers
  const el = (tag, props = {}, ...children) => {
    const node = Object.assign(document.createElement(tag), props);
    for (const c of children) if (c != null) node.append(c);
    return node;
  };
  const fmt = n => Number(n).toLocaleString("en-US");
  const size = b => (b < 1048576 ? `${Math.round(b / 1024)} kB` : `${(b / 1048576).toFixed(1)} MB`);
  const tableOf = path => TABLES.find(t => t.path === path);
  const levelOf = id => LEVELS.find(l => l.id === id);
  const mainPath = () => levelOf(state.level).file;
  const keyCol = t => {
    const names = t.columns.map(c => c.name);
    return names.includes("protein_id") ? "protein_id" : names.includes("acc") ? "acc" : null;
  };
  const has = (t, col) => t.columns.some(c => c.name === col);

  // ------------------------------------------------------------ CSV reading
  async function readText(url) {
    const response = await fetch(url);
    if (!response.ok) throw new Error(`${response.status} ${response.statusText}`);
    const blob = await response.blob();
    // Look at the bytes, not the extension: some servers already inflate .gz files
    const head = new Uint8Array(await blob.slice(0, 2).arrayBuffer());
    if (head[0] !== 0x1f || head[1] !== 0x8b) return blob.text();
    return new Response(blob.stream().pipeThrough(new DecompressionStream("gzip"))).text();
  }

  function parseCSV(text) {
    const rows = [];
    const end = text.length;
    let row = [], i = 0;
    if (text.charCodeAt(0) === 0xfeff) i = 1;
    while (i < end) {
      let value;
      if (text[i] === '"') {
        value = "";
        i++;
        for (;;) {
          let j = text.indexOf('"', i);
          if (j < 0) j = end;
          value += text.slice(i, j);
          i = j + 1;
          if (text[i] !== '"') break;
          value += '"';
          i++;
        }
      } else {
        let j = i;
        while (j < end && text[j] !== "," && text[j] !== "\n" && text[j] !== "\r") j++;
        value = text.slice(i, j);
        i = j;
      }
      row.push(value);
      if (text[i] === ",") {
        i++;
        if (i >= end) row.push("");
        continue;
      }
      if (text[i] === "\r") i++;
      if (text[i] === "\n") i++;
      if (row.length > 1 || row[0] !== "") rows.push(row);
      row = [];
    }
    if (row.length) rows.push(row);
    while (rows.length && rows[0].length === 1 && rows[0][0].startsWith("#")) rows.shift();
    return rows;
  }

  function load(path) {
    if (!cache.has(path)) {
      const promise = readText(ROOT + path).then(text => {
        const rows = parseCSV(text);
        const header = rows.shift() || [];
        const index = Object.fromEntries(header.map((h, k) => [h, k]));
        return { header, rows, index };
      });
      promise.catch(() => cache.delete(path));
      cache.set(path, promise);
    }
    return cache.get(path);
  }

  // ------------------------------------------------------------ interface
  let root, statusLine, resultBox;

  function build() {
    root.replaceChildren(
      section("1. Rows", levelChoice()),
      section("2. Information", sourcesBox()),
      section("3. Filters", filtersBox()),
      section("4. Columns", el("div", { id: "idr-columns" })),
      el("div", { className: "idr-actions" },
        el("button", { className: "idr-primary", textContent: "Build table", onclick: run }),
        statusLine = el("span", { className: "idr-status", role: "status" })),
      resultBox = el("div", { className: "idr-result" }),
    );
    drawColumns();
  }

  function section(title, ...content) {
    return el("fieldset", { className: "idr-section" }, el("legend", { textContent: title }), ...content);
  }

  function levelChoice() {
    const box = el("div", { className: "idr-choices" });
    for (const level of LEVELS) {
      const input = el("input", { type: "radio", name: "idr-level", value: level.id, checked: level.id === state.level });
      input.onchange = () => {
        state.level = level.id;
        state.added.delete(level.file);
        root.querySelector("#idr-sources").replaceWith(sourcesBox());
        root.querySelector("#idr-state").hidden = !has(tableOf(mainPath()), "state");
        drawColumns();
      };
      const t = tableOf(level.file);
      box.append(el("label", { className: "idr-choice", title: level.help }, input,
        el("span", {}, el("strong", { textContent: level.label }), ` — ${level.help}`,
          t ? el("small", { textContent: ` (${fmt(t.rows)} rows)` }) : null)));
    }
    return box;
  }

  function sourcesBox() {
    const box = el("div", { id: "idr-sources" });
    const sources = [...new Set(TABLES.map(t => t.source))];
    for (const source of sources) {
      const list = TABLES.filter(t => t.source === source && t.path !== mainPath() && keyCol(t));
      if (!list.length) continue;
      const group = el("div", { className: "idr-source" }, el("h4", { textContent: source }));
      for (const t of list) {
        const input = el("input", { type: "checkbox", checked: state.added.has(t.path) });
        input.onchange = () => {
          input.checked ? state.added.add(t.path) : state.added.delete(t.path);
          drawColumns();
        };
        const join = has(t, "entry_id") && has(tableOf(mainPath()), "entry_id") ? "entry_id" : keyCol(t);
        group.append(el("label", { className: "idr-check", title: t.title || t.description || "" }, input,
          el("code", { textContent: t.name }),
          el("small", { textContent: ` ${fmt(t.rows)} rows · ${size(t.bytes)} · joined on ${join}` })));
      }
      box.append(group);
    }
    return box;
  }

  function filtersBox() {
    const splits = el("div", { className: "idr-inline" }, el("span", { className: "idr-label", textContent: "Split" }));
    for (const s of SPLITS) {
      splits.append(el("label", { className: "idr-check" },
        el("input", { type: "checkbox", name: "idr-split", value: s, checked: true }), s));
    }
    const dates = el("div", { className: "idr-inline" },
      el("span", { className: "idr-label", textContent: "Oldest PDB release" }),
      el("label", {}, "from ", el("input", { type: "date", id: "idr-date-from" })),
      el("label", {}, "to ", el("input", { type: "date", id: "idr-date-to" })),
      el("label", { className: "idr-check", title: "proteins without PDB structure have no release date" },
        el("input", { type: "checkbox", id: "idr-no-pdb", checked: true }), "keep proteins without PDB structure"));
    const entryState = el("div", { className: "idr-inline", id: "idr-state", hidden: !has(tableOf(mainPath()), "state") },
      el("span", { className: "idr-label", textContent: "Entry state" }),
      el("label", { className: "idr-check" }, el("input", { type: "checkbox", name: "idr-entry-state", value: "canonical", checked: true }), "canonical"),
      el("label", { className: "idr-check" }, el("input", { type: "checkbox", name: "idr-entry-state", value: "mutation", checked: true }), "mutation"));
    const ids = el("div", { className: "idr-inline" },
      el("label", { className: "idr-label", htmlFor: "idr-ids", textContent: "Proteins" }),
      el("textarea", { id: "idr-ids", rows: 2,
        placeholder: "protein_id, protein_disprot_id or entry_id, separated by spaces, commas or new lines (empty: all)" }));
    return el("div", {}, splits, dates, entryState, ids);
  }

  function drawColumns() {
    const box = root.querySelector("#idr-columns");
    const paths = [mainPath(), ...[...state.added]];
    box.replaceChildren(...paths.map(path => {
      const t = tableOf(path);
      if (!t) return el("p", { textContent: `Missing from tables.json: ${path}` });
      const isMain = path === mainPath();
      const joinKeys = isMain ? [] : ["protein_id", "protein_disprot_id", "entry_id", "acc"];
      const names = t.columns.map(c => c.name).filter(n => !joinKeys.includes(n));
      if (!state.columns.has(path)) state.columns.set(path, new Set(names));
      const chosen = state.columns.get(path);
      const list = el("div", { className: "idr-colgrid" });
      const boxes = [];
      for (const c of t.columns.filter(c => names.includes(c.name))) {
        const input = el("input", { type: "checkbox", checked: chosen.has(c.name) });
        input.onchange = () => (input.checked ? chosen.add(c.name) : chosen.delete(c.name));
        boxes.push([input, c.name]);
        list.append(el("label", { className: "idr-check", title: c.description || "" }, input, el("code", { textContent: c.name })));
      }
      const setAll = value => () => {
        for (const [input, name] of boxes) {
          input.checked = value;
          value ? chosen.add(name) : chosen.delete(name);
        }
      };
      return el("details", { className: "idr-coltable", open: isMain },
        el("summary", {}, el("code", { textContent: t.name }), isMain ? " (rows)" : "",
          el("button", { type: "button", textContent: "all", onclick: setAll(true) }),
          el("button", { type: "button", textContent: "none", onclick: setAll(false) })),
        list);
    }));
  }

  // ------------------------------------------------------------ building the table
  const checked = name => [...root.querySelectorAll(`input[name="${name}"]:checked`)].map(i => i.value);

  async function run() {
    const paths = [mainPath(), ...state.added];
    status(`Loading ${paths.length + (paths.includes(PROTEINS_FILE) ? 0 : 1)} table(s)…`);
    let data;
    try {
      data = await Promise.all([PROTEINS_FILE, ...paths].map(load));
    } catch (e) {
      status(`Could not load the tables (${e.message}). Open the page through a web server, not as a local file.`, true);
      return;
    }
    await new Promise(r => setTimeout(r)); // let the status message show
    const [proteins, main, ...joined] = data;

    // ---- filters (protein level, from the protein table)
    const splits = new Set(checked("idr-split"));
    const from = root.querySelector("#idr-date-from").value;
    const to = root.querySelector("#idr-date-to").value;
    const keepNoPdb = root.querySelector("#idr-no-pdb").checked;
    const pi = proteins.index;
    const allowed = new Set();
    for (const r of proteins.rows) {
      if (!splits.has(r[pi.cluster_dataset_label])) continue;
      const date = r[pi.protein_oldest_pdb_release_date] || "";
      if (!date || date === "missing") {
        if (!keepNoPdb && (from || to)) continue;
      } else {
        if (from && date < from) continue;
        if (to && date > to) continue;
      }
      allowed.add(r[pi.protein_id]);
    }
    const ids = new Set(root.querySelector("#idr-ids").value.split(/[\s,;]+/).filter(Boolean));
    const states = new Set(checked("idr-entry-state"));
    const mi = main.index;
    const pick = (row, col) => (col in mi ? row[mi[col]] : undefined);
    let rows = main.rows.filter(r => {
      if (!allowed.has(pick(r, "protein_id"))) return false;
      if ("state" in mi && !states.has(r[mi.state])) return false;
      if (ids.size && !(ids.has(pick(r, "protein_id")) || ids.has(pick(r, "protein_disprot_id")) || ids.has(pick(r, "entry_id")))) return false;
      return true;
    });

    // ---- columns and joins
    const mainTable = tableOf(mainPath());
    const plan = [{ table: mainTable, data: main, cols: selected(mainTable, main) }];
    joined.forEach((d, k) => {
      const t = tableOf(paths[k + 1]);
      const onEntry = "entry_id" in d.index && "entry_id" in mi;
      plan.push({ table: t, data: d, cols: selected(t, d),
        key: onEntry ? "entry_id" : keyCol(t), mainKey: onEntry ? "entry_id" : "protein_id" });
    });
    const counts = {};
    for (const p of plan) for (const c of p.cols) counts[c.name] = (counts[c.name] || 0) + 1;
    const header = plan.flatMap((p, k) => p.cols.map(c =>
      k > 0 && counts[c.name] > 1 ? `${p.table.name}.${c.name}` : c.name));
    if (!header.length) return status("Select at least one column.", true);

    let out = rows.map(r => plan[0].cols.map(c => r[c.k] ?? ""));
    const notes = [];
    for (const p of plan.slice(1)) {
      const groups = new Map();
      const k = p.data.index[p.key];
      for (const r of p.data.rows) {
        const g = groups.get(r[k]);
        g ? g.push(r) : groups.set(r[k], [r]);
      }
      let most = 0;
      for (const g of groups.values()) most = Math.max(most, g.length);
      if (most > 1) notes.push(`${p.table.name}: up to ${fmt(most)} rows per ${p.key}`);
      const empty = p.cols.map(() => "");
      const mk = mi[p.mainKey];
      const next = [];
      for (let n = 0; n < rows.length; n++) {
        const matches = groups.get(rows[n][mk]);
        if (!matches) {
          next.push([out[n], empty]);
        } else {
          for (const m of matches) next.push([out[n], p.cols.map(c => m[c.k] ?? "")]);
        }
        if (next.length > MAX_ROWS) {
          return status(`The join gives more than ${fmt(MAX_ROWS)} rows: add filters or fewer tables.`, true);
        }
      }
      // rows of the main table follow their output rows, for the next join
      const nextRows = [];
      for (let n = 0; n < rows.length; n++) {
        const c = (groups.get(rows[n][mk]) || [null]).length;
        for (let j = 0; j < c; j++) nextRows.push(rows[n]);
      }
      rows = nextRows;
      out = next.map(([a, b]) => a.concat(b));
    }
    state.result = { header, rows: out, numeric: header.map((_, c) => isNumeric(out, c)) };
    state.sort = null;
    status(`${fmt(out.length)} rows × ${header.length} columns` + (notes.length ? ` — several rows per key in ${notes.join("; ")}` : ""));
    drawResult();
  }

  function selected(table, data) {
    const chosen = state.columns.get(table.path) || new Set();
    return data.header.map((name, k) => ({ name, k })).filter(c => chosen.has(c.name));
  }

  function isNumeric(rows, c) {
    let seen = 0;
    for (let n = 0; n < rows.length && seen < 200; n++) {
      const v = rows[n][c];
      if (v === "" || v === "NaN" || v === "missing") continue;
      if (isNaN(v)) return false;
      seen++;
    }
    return seen > 0;
  }

  function status(text, error = false) {
    statusLine.textContent = text;
    statusLine.classList.toggle("idr-error", error);
  }

  // ------------------------------------------------------------ result
  function drawResult() {
    const { header } = state.result;
    const search = el("input", { type: "search", placeholder: "Search in the result", className: "idr-search" });
    let timer;
    search.oninput = () => { clearTimeout(timer); timer = setTimeout(() => applySearch(search.value), 250); };
    resultBox.replaceChildren(
      el("div", { className: "idr-inline" }, search,
        el("button", { className: "idr-primary", textContent: "Download CSV", onclick: () => download(false) }),
        el("button", { textContent: "Download CSV.gz", onclick: () => download(true) })),
      el("div", { className: "idr-scroll" }, el("table", { className: "idr-table" },
        el("thead", {}, el("tr", {}, ...header.map((h, c) => {
          const b = el("button", { textContent: h, title: "sort" });
          b.onclick = () => sortBy(c);
          return el("th", { className: state.result.numeric[c] ? "idr-num" : "" }, b);
        }))),
        el("tbody", { id: "idr-body" }))),
      el("div", { className: "idr-inline idr-pager" },
        el("span", { id: "idr-range" }),
        el("button", { id: "idr-prev", textContent: "Previous", onclick: () => { state.page--; drawPage(); } }),
        el("button", { id: "idr-next", textContent: "Next", onclick: () => { state.page++; drawPage(); } })),
    );
    applySearch("");
  }

  function applySearch(text) {
    const q = text.trim().toLowerCase();
    const rows = state.result.rows;
    state.view = q ? rows.filter(r => r.some(v => v.toLowerCase().includes(q))) : rows.slice();
    if (state.sort) sortView();
    state.page = 0;
    drawPage();
  }

  function sortBy(c) {
    state.sort = { c, dir: state.sort && state.sort.c === c ? -state.sort.dir : 1 };
    sortView();
    state.page = 0;
    drawPage();
    resultBox.querySelectorAll("th").forEach((th, k) => {
      th.ariaSort = k === c ? (state.sort.dir > 0 ? "ascending" : "descending") : null;
    });
  }

  function sortView() {
    const { c, dir } = state.sort;
    if (state.result.numeric[c]) {
      const num = v => (v === "" || v === "NaN" || v === "missing" ? NaN : Number(v));
      state.view.sort((a, b) => {
        const x = num(a[c]), y = num(b[c]);
        return isNaN(x) || isNaN(y) ? isNaN(x) - isNaN(y) : (x - y) * dir; // empty values last
      });
    } else {
      const collator = new Intl.Collator("en", { numeric: true });
      state.view.sort((a, b) => collator.compare(a[c], b[c]) * dir);
    }
  }

  function drawPage() {
    const n = state.view.length;
    const a = state.page * PAGE_SIZE, b = Math.min(a + PAGE_SIZE, n);
    const numeric = state.result.numeric;
    resultBox.querySelector("#idr-body").replaceChildren(...state.view.slice(a, b).map(r =>
      el("tr", {}, ...r.map((v, c) => el("td", {
        textContent: v.length > 60 ? v.slice(0, 60) + "…" : v,
        title: v.length > 60 ? v.slice(0, 2000) : "",
        className: numeric[c] ? "idr-num" : "",
      })))));
    resultBox.querySelector("#idr-range").textContent = n
      ? `Rows ${fmt(a + 1)}–${fmt(b)} of ${fmt(n)}` + (n !== state.result.rows.length ? ` (search in ${fmt(state.result.rows.length)})` : "")
      : "No row.";
    resultBox.querySelector("#idr-prev").disabled = state.page === 0;
    resultBox.querySelector("#idr-next").disabled = b >= n;
  }

  async function download(gzip) {
    const field = v => (/[",\r\n]/.test(v) ? `"${v.replaceAll('"', '""')}"` : v);
    const parts = [state.result.header.map(field).join(",") + "\n"];
    let chunk = [];
    for (const r of state.view) {
      chunk.push(r.map(field).join(","));
      if (chunk.length === 50000) { parts.push(chunk.join("\n") + "\n"); chunk = []; }
    }
    if (chunk.length) parts.push(chunk.join("\n") + "\n");
    let blob = new Blob(parts, { type: "text/csv" });
    if (gzip) {
      blob = await new Response(blob.stream().pipeThrough(new CompressionStream("gzip"))).blob();
      blob = new Blob([blob], { type: "application/gzip" });
    }
    const name = `idrbindingdataset_${{ protein: "proteins", entry: "entries", residue: "residues" }[state.level]}${gzip ? ".csv.gz" : ".csv"}`;
    const a = el("a", { href: URL.createObjectURL(blob), download: name });
    document.body.append(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(a.href), 60000);
  }

  // ------------------------------------------------------------ start
  async function start() {
    root = document.getElementById("idr-explorer");
    if (!root) return;
    root.textContent = "Loading the table index…";
    try {
      const response = await fetch(ROOT + "assets/tables.json");
      if (!response.ok) throw new Error(response.status);
      TABLES = await response.json();
    } catch (e) {
      root.textContent = "Could not load assets/tables.json. Build the documentation with docs/make.jl and open it through a web server.";
      return;
    }
    build();
  }

  window.IDRExplorer = { parseCSV };   // for tests
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", start);
  else start();
})();
