// --- the Medicines tab ----------------------------------------------------------------------

// The state chosen by a chip, or none; what each medicine's state is, `genokeeper.medicines` says.
let medState = "";

// What one statement says: a gene that was read and asks for nothing, or was not read, in one
// line; any other as its row in the Results tab does, with how accurate it is and the ordinary
// test that answers better. Of an HLA result, only the alleles this medicine's guideline names.
function medicineGene({ gene, id, state: known, alleles }, asks) {
  const f = data.items[id] && item(id);
  const words = M.medicine_lines[known === "not_read" && gene.includes("*") ? "allele" : known] ?? M.medicine_states[known];
  const typed = alleles && phenotypeText(alleles);
  if (!f) return el("div", "", `${gene}: ${words}`);
  if (known === "read" && !asks) return el("div", "", `${gene}: ${words}, ${typed || f.gene_call.diplotype}`);
  const line = el("div", "", `${gene}: ${typed || headline(f)}${known === "partly" ? `; ${words}` : ""}`);
  line.append(el("div", "note", markerLine(f)), accuracy(f), ...heldBack(f));
  return line;
}

// The sources' records on one medicine that say the same of one gene (`sameWords`) are one line
// with their number, which opens each of them whole; on paper they stand open. Only the place, the
// record's other medicines and how sure the reading is may differ between them, and the line gives
// the least sure one.
function sameWords(g) {
  const f = data.items[g.id];
  const { type, classification, category, direction } = f?.claim ?? {};
  const record = classification === "drug_response" || type === "pharmgkb_clinical_annotation";
  if (!record) return g;
  return [g.gene, g.state, f.validity.source_level, f.validity.reason, f.genotype?.dosage, category, direction, f.better_test, Boolean(f.behind)].join("|");
}
let folds = [];
let shut = [];
window.addEventListener("beforeprint", () => {
  shut = folds.filter((fold) => !fold.open);
  for (const fold of shut) fold.open = true;
});
window.addEventListener("afterprint", () => {
  for (const fold of shut) fold.open = false;
});
function medicineGenes(m, asks) {
  const groups = new Map();
  for (const g of m.genes) groups.set(sameWords(g), [...(groups.get(sameWords(g)) ?? []), g]);
  return [...groups.values()].map((own) => {
    const lines = own.map((g) => medicineGene(g, asks));
    if (own.length === 1) return lines[0];
    // The line speaks of this medicine alone; what else a record names stands in its own.
    const [{ gene, id, state: known }] = own;
    const f = item(id);
    const about = headline({ ...f, claim: { ...f.claim, drugs: [{ drug: m.name }], condition: `${m.name}_response` } });
    const fold = el("details");
    const [least] = own.map((g) => item(g.id)).sort((a, b) => (b.reliability.p_wrong ?? 1) - (a.reliability.p_wrong ?? 1));
    const line = el("summary", "", `${gene}: ${about}${known === "partly" ? `; ${M.medicine_lines.partly ?? M.medicine_states.partly}` : ""} · ${t("same_records", { n: own.length, copies: f.genotype?.dosage ?? "—" })}`);
    line.append(el("div", "note", t("least_sure", { accuracy: accuracyText(least) })));
    fold.append(line, ...lines);
    folds.push(fold);
    return fold;
  });
}

// What else the run holds on a gene (`genokeeper.medicines.held`): a count by kind, which opens
// its rows. No judgement, and no part in the medicine's state.
function besideGene(gene) {
  const kinds = Object.entries(data.beside[gene] ?? {});
  if (!kinds.length) return [];
  const box = el("div", "note");
  box.append(el("b", "", t("beside", { gene })), ...kinds.map(([kind, { n, rows }]) => {
    const list = el("ul");
    list.append(...rows.map((x) => el("li", "", [term(readable(x.name)), graded(x.says), x.marker, said(x.reason)].filter(Boolean).join(" · "))));
    if (n > rows.length) list.append(el("li", "", t("beside_more", { n: number(n - rows.length) })));
    const fold = el("details");
    fold.append(el("summary", "", `${M.beside_kinds[kind]}: ${number(n)}`), list);
    return fold;
  }));
  return [box];
}

function renderMeds() {
  folds = [];
  document.getElementById("meds-about").textContent = t("meds_about", { n: data.medicines.length, tab: t("tab_feed") });
  const { state: looked, genes: read, n } = data.searched;
  const search = { listed: "meds_searched_listed", unrecorded: "meds_searched_unrecorded", none: "meds_searched_none" }[looked];
  document.getElementById("meds-searched").textContent = t(search, { n, genes: read.join(", ") || t("none") });
  const q = state.search.trim().toLowerCase();
  const found = data.medicines.filter((m) => [m.name, m.name_ru || "", ...m.genes.map((g) => g.gene)].some((name) => name.toLowerCase().includes(q)));
  document.getElementById("meds-none").textContent = found.length ? "" : t("meds_none", { q: state.search.trim(), tab: t("tab_feed") });
  document.getElementById("meds-chips").replaceChildren(...["", ...Object.keys(M.medicine_states)].map((name) => {
    const n = found.filter((m) => !name || m.state === name).length;
    const chip = el("button", name === medState ? "chip on" : "chip", `${name ? M.medicine_states[name] : t("chip_all")}: ${number(n)}`);
    chip.type = "button";
    chip.addEventListener("click", () => {
      medState = name;
      renderMeds();
    });
    return chip;
  }));
  document.getElementById("meds").replaceChildren(...found.filter((m) => !medState || m.state === medState).map((m) => {
    const line = el("tr");
    const [name, known, genes] = [el("td"), el("td", "", (m.state === "advice" && M.medicine_notes[m.name]) || M.medicine_states[m.state]), el("td")];
    // The page's language first; an English page names the Russian one too, since both are searched.
    const [first, second] = lang === "ru" && m.name_ru ? [m.name_ru, m.name] : [m.name, m.name_ru];
    name.append(el("b", "", first), ...(second ? [el("div", "note", second)] : []));
    if (m.guidelines.length) known.append(el("div", "note", t("meds_by", { by: m.guidelines.join(", ") })));
    genes.append(...medicineGenes(m, ["matters", "advice"].includes(m.state)), ...[...new Set(m.genes.map((g) => g.gene))].flatMap(besideGene));
    line.append(name, known, genes);
    return line;
  }));
}

TABS.meds = { render: renderMeds, controls: ["search"] };
