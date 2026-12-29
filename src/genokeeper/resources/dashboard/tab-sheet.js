// --- the Doctor sheet: one page to print ------------------------------------------------------

// The same whatever the reader chose or opened: the default thresholds, no search, and never a
// result of the closed topic (`closed`, not `shows`). No score is for a doctor (`audience`).
const SHEET_GROUPS = ["doctor", "prescriber", "family"];

function sheetResult(f) {
  const line = el("li");
  line.append(el("b", "", f.gene ? `${f.gene}: ${headline(f)}` : headline(f)), el("div", "", markerLine(f)),
    labelled(t("evidence"), M.levels[f.validity.level][0]), accuracy(f));
  const medicines = data.medicines.filter((m) => m.genes.some((g) => g.id === f.id)).map((m) => term(m.name));
  if (medicines.length) line.append(labelled(t("sheet_medicines"), medicines.join(", ")));
  return line;
}

function sheetTest(check) {
  const line = el("li");
  const why = Object.entries(check.reasons).map(([reason, genes]) => unreadText(check, reason, genes)).join("; ");
  line.append(el("b", "", check.names[lang][0]), ` (${geneList(check.genes)}): ${M.check_states[check.state]}; ${why}. `, labelled(t("check_better"), check.better[lang]));
  return line;
}

function sheetPart(title, lines, empty) {
  const box = el("ul");
  box.append(...lines);
  return [el("h3", "", title), lines.length ? box : el("p", "", empty)];
}

function renderSheet() {
  const print = el("button", "chip", t("sheet_print"));
  print.type = "button";
  print.addEventListener("click", () => window.print());
  document.getElementById("sheet-send").replaceChildren(el("div", "", t("sheet_send")), print);
  document.getElementById("sheet-title").textContent = t("sheet_title");
  document.getElementById("sheet-about").textContent = t("sheet_about");
  const found = data.views[data.default].findings.filter((id) => !closed.has(id)).map((id) => data.items[id]);
  const unread = data.checks.familiar.filter((c) => !closed.has(c.id) && c.state !== "checked");
  const genes = [...new Set(data.medicines.flatMap((m) => m.genes.filter((g) => g.state === "not_read").map((g) => g.gene)))].sort();
  document.getElementById("sheet").replaceChildren(
    ...SHEET_GROUPS.flatMap((name) => sheetPart(M.sheet_groups[name], found.filter((f) => f.audience === name).map(sheetResult), t("sheet_empty"))),
    ...sheetPart(t("sheet_unread"), [...unread.map(sheetTest), ...(genes.length ? [el("li", "", t("sheet_genes", { genes: genes.join(", ") }))] : [])], t("sheet_all_read")),
    el("p", "", t("checks_unseen_always")),
    el("h3", "", t("sheet_left_out")),
    el("p", "", t("sheet_left_out_text")),
  );
}

TABS.sheet = { render: renderSheet, controls: [] };
