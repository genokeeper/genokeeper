// --- the Medicines tab ----------------------------------------------------------------------

// The state chosen by a chip, or none; what each medicine's state is, `genokeeper.medicines` says.
let medState = "";

// What one statement says: a typical or unread gene in one line, any other as its row in the
// Results tab does, with how accurate it is and the ordinary test that answers better.
function medicineGene({ gene, id, state: known, doubts }) {
  const f = data.items[id] && item(id);
  const said = M.medicine_states[known];
  if (known === "typical") return el("div", "", `${gene}: ${said} (${f.gene_call.diplotype})`);
  if (!f) return el("div", "", `${gene}: ${said}`);
  // An ordinary result that is not called typical says what holds it back.
  const why = doubts.length ? doubts.map((name) => M.medicine_doubts[name]).join("; ") : said;
  const line = el("div", "", `${gene}: ${headline(f)}${known === "partly" ? `; ${why}` : ""}`);
  line.append(el("div", "note", markerLine(f)), accuracy(f), ...heldBack(f));
  return line;
}

function renderMeds() {
  document.getElementById("meds-about").textContent = t("meds_about", { n: data.medicines.length, tab: t("tab_feed") });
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
    const [name, known, genes] = [el("td"), el("td", "", M.medicine_states[m.state]), el("td")];
    // The page's language first; an English page names the Russian one too, since both are searched.
    const [first, second] = lang === "ru" && m.name_ru ? [m.name_ru, m.name] : [m.name, m.name_ru];
    name.append(el("b", "", first), ...(second ? [el("div", "note", second)] : []));
    genes.append(...m.genes.map(medicineGene));
    line.append(name, known, genes);
    return line;
  }));
}

TABS.meds = { render: renderMeds, controls: ["search"] };
