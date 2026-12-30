// --- the page: its tabs, its hash and its controls ------------------------------------------

const CONTROLS = ["search", "chips", "groups", "matrix"];
function render() {
  for (const [cell, r, v] of CELLS) {
    const n = count(`${r}|${v}|${state.topic}`);
    const marked = cell.className ? [el("small", "", t("default_cell"))] : [];
    cell.replaceChildren(number(n), ...marked);
    cell.setAttribute("aria-pressed", String(r === state.reliability && v === state.validity));
    const name = t("cell_label", { n, count: number(n), row: M.matrix_rows[r], column: M.matrix_columns[v] });
    cell.setAttribute("aria-label", [name, ...marked.map((m) => m.textContent)].join(", "));
  }
  for (const name of Object.keys(TABS)) {
    document.getElementById(`tab-${name}`).className = name === state.tab ? "tab on" : "tab";
    document.getElementById(`${name}-view`).hidden = name !== state.tab;
  }
  const { render: draw, controls } = TABS[state.tab];
  for (const id of CONTROLS) document.getElementById(id).hidden = !controls.includes(id);
  draw();
}

// The view in the URL's hash, `#tab=<name>&rel=0..2&ev=0..3&tier=first|all&topic=<topic>
// &for=<group>&q=<text>`, so a link opens one exact view (from file:// too); an unknown key or value is ignored.
const HASH_SCALES = bare({ rel: "reliability", ev: "validity" });
function readHash() {
  for (const pair of location.hash.replace(/^#/, "").split("&")) {
    const at = pair.indexOf("=");
    if (at < 0) continue;
    const key = pair.slice(0, at);
    let value;
    try {
      value = decodeURIComponent(pair.slice(at + 1));
    } catch {
      continue; // a cut %-escape
    }
    if (key === "tab" && value in TABS) state.tab = value;
    else if (key in HASH_SCALES && /^[0-9]$/.test(value)) {
      const levels = SCALES[HASH_SCALES[key]];
      if (Number(value) < levels.length) Object.assign(state, { [HASH_SCALES[key]]: levels[Number(value)], chosen: true });
    } else if (key === "tier" && ["first", "all"].includes(value)) [tab.tier, state.chosen] = [value, true];
    else if (key === "topic" && `${state.reliability}|${state.validity}|${value}` in data.views) state.topic = value;
    else if (key === "q") state.search = value;
    else if (key === "for" && value in GROUPS) state.group = value;
  }
  // Folded to one line by a link that carries a filter, so that its row is in view.
  document.getElementById("groups").open = !(state.search || state.topic || state.group);
  if (state.tab === "sheet") writeHash();
}

// The view written back when a control moves, replacing the history entry; the default pair
// is left out, so a copied link opens the Changes tab as an unchosen one does. The Changes
// tab's tier is written where reopening may not derive it: "all", or one chosen at the default pair.
// The sheet's says the tab alone: a browser may print the address, on paper for somebody else.
function writeHash() {
  if (state.tab === "sheet") return history.replaceState(null, "", "#tab=sheet");
  const parts = [`tab=${state.tab}`];
  const pair = state.reliability !== reliability || state.validity !== validity;
  if (pair) parts.push(`rel=${SCALES.reliability.indexOf(state.reliability)}`, `ev=${SCALES.validity.indexOf(state.validity)}`);
  if (state.tab === "changes" && (tab.tier === "all" || (state.chosen && !pair))) parts.push(`tier=${tab.tier}`);
  if (state.topic) parts.push(`topic=${encodeURIComponent(state.topic)}`);
  if (state.group) parts.push(`for=${state.group}`);
  if (state.search) parts.push(`q=${encodeURIComponent(state.search)}`);
  history.replaceState(null, "", `#${parts.join("&")}`);
}

for (const name of Object.keys(TABS)) {
  document.getElementById(`tab-${name}`).addEventListener("click", () => {
    state.tab = name;
    render();
    writeHash();
  });
}

const search = document.getElementById("search");
state.search = search.value; // a value the browser kept across a reload
readHash();
search.value = state.search;
search.addEventListener("input", () => {
  state.search = search.value;
  render();
  writeHash();
});
// The matrix that sets both thresholds, as the demo's landing: genotype reliability down the
// side, "high only" on top, strength of evidence across; `render` counts each cell's view.
const matrix = document.getElementById("matrix");
// Each head in full, and short for a phone's width (`dashboard.css`).
function head(long, short, className) {
  const span = el("span", className);
  span.append(el("span", "long", long), el("span", "short", short));
  return span;
}
const CELLS = [...SCALES.reliability].reverse().flatMap((r) => SCALES.validity.map((v) => {
  const cell = el("button", r === reliability && v === validity ? "default" : "");
  cell.type = "button";
  cell.addEventListener("click", () => {
    Object.assign(state, { reliability: r, validity: v });
    render();
    writeHash();
  });
  return [cell, r, v];
}));
// An edited hash is the view, read from the defaults as on load; `replaceState` fires no
// `hashchange`, so writing the view back never loops.
window.addEventListener("hashchange", () => {
  Object.assign(state, { reliability, validity, topic, search: "", group: "", tab: "feed", chosen: false });
  tab.tier = "first";
  readHash();
  search.value = state.search;
  render();
});
// What stands outside the tabs, in the page's language; a title of the demo's own stays.
const TITLES = Object.values(data.messages).map((m) => m.page_title);
function renderFrame() {
  document.documentElement.setAttribute("lang", lang);
  if (TITLES.includes(document.title)) document.title = t("page_title");
  document.getElementById("page-title").textContent = t("page_title");
  document.getElementById("intended-use").textContent = t("intended_use");
  // A run built from a VCF says so, and whether its confidence numbers are on DRAGEN's older
  // scale; a run from reads says a depth far from the calibration's (`other_depth`).
  const { clinvar, genokeeper, calls_from: caller, calls_scale: scale, other_depth: depth, rates_from_linux: linux } = data.versions;
  const [ours, measured] = (depth || "").split(" vs ");
  const calls = caller ? t("calls_note", { caller }) : depth && t("other_depth_note", { ours, measured });
  document.getElementById("calls-note").textContent = [calls, scale && t("calls_scale_note"), linux && t("linux_rates_note")].filter(Boolean).join(" ");
  search.setAttribute("aria-label", t("search_label"));
  search.setAttribute("placeholder", t("search_placeholder"));
  document.getElementById("languages").setAttribute("aria-label", t("language"));
  for (const name of Object.keys(data.messages)) {
    document.getElementById(`lang-${name}`).setAttribute("aria-pressed", String(name === lang));
  }
  for (const name of Object.keys(TABS)) document.getElementById(`tab-${name}`).textContent = t(`tab_${name}`);
  matrix.setAttribute("aria-label", t("matrix_axis"));
  matrix.replaceChildren(el("span", "", t("matrix_axis")), ...SCALES.validity.map((v) => head(M.matrix_columns[v], M.matrix_columns_short[v], "ev")),
    ...CELLS.flatMap(([cell, r], i) => (i % SCALES.validity.length ? [cell] : [head(M.matrix_rows[r], M.matrix_rows_short[r], "rel"), cell])));
  // The run, ClinVar's release and genokeeper's version; every version and digest in a closed disclosure.
  const first = [t("footer", { run: data.run_id }), clinvar && `ClinVar ${iso(clinvar)}`, genokeeper && `genokeeper ${genokeeper}`];
  const versions = el("details");
  versions.append(el("summary", "", t("versions_digests")), el("div", "", Object.entries(data.versions).map(([tool, version]) => `${tool} ${version}`).join(", ")));
  document.getElementById("footer").replaceChildren(el("div", "", first.filter(Boolean).join(" · ")), versions);
}
// The page drawn again in place: the open rows stay open, by their order, which `draw` does not
// change, and so does the row at the top of the window.
function redraw(draw) {
  const rows = () => [...document.querySelectorAll("details")];
  const open = rows().map((row) => row.open);
  const places = () => [...document.querySelectorAll("details, tr")].map((row) => row.getBoundingClientRect());
  const at = window.scrollY ? places().findIndex((place) => place.bottom > 0) : -1;
  const top = at < 0 ? 0 : places()[at].top;
  draw();
  rows().forEach((row, i) => { row.open = open[i]; });
  if (at >= 0) window.scrollBy(0, places()[at].top - top);
}
// The other language, in place: the tab and the filters stay.
function switchTo(name) {
  redraw(() => {
    speak(name);
    renderFrame();
    render();
  });
  try {
    localStorage.setItem(CHOICE, name);
  } catch {} // as when it was read
}
for (const name of Object.keys(data.messages)) {
  document.getElementById(`lang-${name}`).addEventListener("click", () => switchTo(name));
}
renderFrame();
render();
