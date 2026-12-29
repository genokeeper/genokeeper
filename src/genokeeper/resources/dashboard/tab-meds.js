// --- the Medicines tab ----------------------------------------------------------------------

// The state chosen by a chip, or none; what each medicine's state is, `genokeeper.medicines` says.
let medState = "";

// What one statement says: a gene that was read and asks for nothing, or was not read, in one
// line; any other as its row in the Results tab does, with how accurate it is and the ordinary
// test that answers better. Of an HLA result, only the alleles this medicine's guideline names.
function medicineGene({ gene, id, state: known, alleles }, asks) {
  const f = data.items[id] && item(id);
  const said = M.medicine_lines[known === "not_read" && gene.includes("*") ? "allele" : known] ?? M.medicine_states[known];
  const typed = alleles && phenotypeText(alleles);
  if (!f) return el("div", "", `${gene}: ${said}`);
  if (known === "read" && !asks) return el("div", "", `${gene}: ${said}, ${typed || f.gene_call.diplotype}`);
  const line = el("div", "", `${gene}: ${typed || headline(f)}${known === "partly" ? `; ${said}` : ""}`);
  line.append(el("div", "note", markerLine(f)), accuracy(f), ...heldBack(f));
  return line;
}

// What else the run holds on a gene (`genokeeper.medicines.held`): a count by kind, which opens
// its rows. No judgement, and no part in the medicine's state.
function besideGene(gene) {
  const kinds = Object.entries(data.beside[gene] ?? {});
  if (!kinds.length) return [];
  const box = el("div", "note");
  box.append(el("b", "", t("beside", { gene })), ...kinds.map(([kind, { n, rows }]) => {
    const list = el("ul");
    list.append(...rows.map((x) => el("li", "", [term(x.name), readable(x.says), x.marker, term(x.reason ?? "")].filter(Boolean).join(" · "))));
    if (n > rows.length) list.append(el("li", "", t("beside_more", { n: number(n - rows.length) })));
    const fold = el("details");
    fold.append(el("summary", "", `${M.beside_kinds[kind]}: ${number(n)}`), list);
    return fold;
  }));
  return [box];
}

function renderMeds() {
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
    genes.append(...m.genes.map((g) => medicineGene(g, ["matters", "advice"].includes(m.state))), ...[...new Set(m.genes.map((g) => g.gene))].flatMap(besideGene));
    line.append(name, known, genes);
    return line;
  }));
}

TABS.meds = { render: renderMeds, controls: ["search"] };
