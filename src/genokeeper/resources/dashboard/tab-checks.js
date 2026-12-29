// --- the "What was checked" tab ---------------------------------------------------------------

// The state chosen by a chip, or none; what was read of each line,
// `genokeeper.checks` says.
let checkState = "";
const GENES_SHOWN = 8;
const geneList = (genes) => (genes.length > GENES_SHOWN
  ? t("check_genes_more", { genes: genes.slice(0, GENES_SHOWN).join(", "), n: genes.length - GENES_SHOWN })
  : genes.join(", "));

// What was not read, with its genes where it is not every gene of the line.
const unreadText = (check, reason, genes) => (genes.length < check.genes.length ? `${geneList(genes)}: ` : "") + M.check_reasons[reason];

// The results on `gene`, of the topics that speak of a disease: those the Results tab shows at
// its default thresholds, then those only its lowest thresholds show. A button opens them there.
function checkResults(gene) {
  const at = (view) => data.views[view].findings.filter((id) => shows(id) && data.items[id].gene === gene && ["risks", "carrier"].includes(data.items[id].topic));
  const shown = at(data.default).length;
  const weaker = at("low|conflicting|").length - shown;
  return [["check_results", shown, reliability, validity], ["check_weaker", weaker, "low", "conflicting"]].filter(([, n]) => n).map(([key, n, ...at]) => {
    const open = el("button", "link", t(key, { gene, n }));
    open.type = "button";
    open.addEventListener("click", () => {
      Object.assign(state, { reliability: at[0], validity: at[1], topic, group: "", search: gene, tab: "feed" });
      search.value = gene;
      render();
      writeHash();
    });
    return open;
  });
}

function checkLine(check) {
  const line = el("tr");
  const [name, known, read] = [el("td"), el("td", "", M.check_states[check.state]), el("td")];
  name.append(...check.names[lang].map((text) => el("div", "", text)), el("div", "note", geneList(check.genes)));
  for (const [reason, genes] of Object.entries(check.reasons)) read.append(el("div", "", unreadText(check, reason, genes)));
  if (check.blind) read.append(labelled(t("check_blind"), check.blind[lang]), el("br"), labelled(t("check_better"), check.better[lang]));
  for (const open of check.genes.flatMap(checkResults)) read.append(el("div"), open);
  line.append(name, known, read);
  return line;
}

function renderChecks() {
  document.getElementById("checks-about").textContent = t("checks_about", { tab: t("tab_feed") });
  document.getElementById("checks-unseen").textContent = `${t("checks_unseen_always")} ${t("checks_unseen", { tab: t("tab_feed") })}`;
  const q = state.search.trim().toLowerCase();
  const matches = (check) => shows(check.id) && [...check.genes, ...Object.values(check.names).flat()].some((text) => text.toLowerCase().includes(q));
  const familiar = data.checks.familiar.filter(matches);
  const conditions = data.checks.conditions.filter(matches);
  document.getElementById("checks-none").textContent = familiar.length + conditions.length ? "" : t("checks_none", { q: state.search.trim(), tab: t("tab_feed") });
  const chosen = (check, name) => !name || check.state === name;
  // A chip counts the list; the familiar tests stand above it with the same states.
  document.getElementById("checks-chips").replaceChildren(...["", ...Object.keys(M.check_states)].map((name) => {
    const text = name ? M.check_states[name] : t("chip_all");
    const chip = el("button", name === checkState ? "chip on" : "chip", `${text}: ${number(conditions.filter((c) => chosen(c, name)).length)}`);
    chip.type = "button";
    chip.addEventListener("click", () => {
      checkState = name;
      renderChecks();
    });
    return chip;
  }));
  const above = familiar.filter((c) => chosen(c, checkState));
  document.getElementById("checks-familiar-title").textContent = above.length ? t("checks_familiar") : "";
  document.getElementById("checks-familiar").replaceChildren(...above.map(checkLine));
  const listed = conditions.filter((c) => chosen(c, checkState));
  document.getElementById("checks-title").textContent = listed.length ? t("checks_all") : "";
  document.getElementById("checks-areas").replaceChildren(...Object.entries(M.check_areas).flatMap(([area, title]) => {
    const own = listed.filter((c) => c.area === area);
    if (!own.length) return [];
    const box = el("details", "fold");
    // A search opens what it found.
    box.open = q !== "";
    const table = el("table", "meds");
    table.append(...own.map(checkLine));
    const states = Object.entries(M.check_states).map(([name, text]) => [text, own.filter((c) => c.state === name).length]);
    box.append(el("summary", "", `${title}: ${states.filter(([, n]) => n).map(([text, n]) => `${text} ${number(n)}`).join(", ")}`), table);
    return [box];
  }));
}

TABS.checks = { render: renderChecks, controls: ["search"] };
