// --- the Doctor sheet: one page to print ------------------------------------------------------

// The same whatever the reader chose or opened: the default thresholds, no search, and never a
// result of the closed topic (`closed`, not `shows`; `data.items`, not `item`, so that a record
// naming one of its diseases beside another prints without it and without a word of it). No score is for a doctor (`audience`).
// One rule for paper: what is left out is named by kind and count (`leftOut`), and a printed
// result carries every caution stored with it (`cautions`).
const SHEET_GROUPS = ["doctor", "prescriber", "family"];
const openly = (ids) => ids.filter((id) => !closed.has(id)).map((id) => data.items[id]);

// A disease in the page's language: by the list of "What was checked", else by `term`.
function diseaseName(name) {
  for (const { names } of [...data.checks.familiar, ...data.checks.conditions]) {
    const at = names.en.findIndex((own) => own.toLowerCase() === name.toLowerCase());
    if (at >= 0) return names[lang][at];
  }
  return term(name);
}

function cautions(f) {
  const warnings = [...(f.reliability.warnings ?? []), ...(f.gene_call?.warnings ?? [])].filter((w) => !w.startsWith("heteroplasmy"));
  const parts = [f.validity.reason, ...warnings].filter(Boolean).map((text) => text.split("; ").map(term).join("; "));
  if (["chrX", "chrY"].includes(contig(f))) parts.push(t("haploid_note"));
  return [...new Set(parts)];
}

function sheetResult(f) {
  const line = el("li");
  const means = M.sheet_means[f.copies_mean];
  const evidence = `${t("evidence")}: ${M.levels[f.validity.level][0]}`;
  // A ClinVar finding as gene, disease, copies and what they usually mean; any other as its row.
  if (means) {
    const named = [...new Set(f.diseases.map(diseaseName))];
    const [, said, stars] = /^(.*?)( \(\d★\))?$/.exec(readable(f.validity.source_level));
    // The diseases that need two copies stand apart, as in the Results tab.
    const two = f.claim.two_copies_condition;
    const none = t(two ? "sheet_no_own_disease" : "sheet_no_disease");
    const apart = two ? t("two_copies", { names: two.split("|").map((name) => diseaseName(readable(name))).join(", ") }) : "";
    line.append(el("b", "", `${f.gene}: ${named.length ? firstThree(named) : none}${apart}`),
      el("div", "", `${M.sheet_copies[f.genotype.dosage]}. ${means}`),
      el("div", "note", [`ClinVar: ${term(said)}${stars ?? ""}`, f.marker.rsid, `GRCh38 ${f.marker.grch38}`, evidence].filter(Boolean).join(" · ")));
  } else {
    line.append(el("b", "", f.gene ? `${f.gene}: ${headline(f)}` : headline(f)), el("div", "note", `${markerLine(f)} · ${evidence}`));
  }
  line.append(accuracy(f));
  const said = clinpgxText(f.claim || {});
  if (said) line.append(said);
  const medicines = data.medicines.filter((m) => m.state === "matters" && m.genes.some((g) => g.id === f.id)).map((m) => term(m.name));
  if (medicines.length) line.append(labelled(t("sheet_medicines"), medicines.join(", ")));
  const notes = cautions(f);
  if (notes.length) line.append(labelled(t("sheet_caution"), notes.join("; ")));
  return line;
}

function sheetPart(title, lines, empty) {
  const box = el("ul");
  box.append(...lines);
  return [el("h3", "", title), lines.length ? box : el("p", "", empty)];
}

// What the Medicines tab says beside the results printed above: the genes not read, and by its
// state every medicine whose result is not printed, so that a prescriber knows to ask.
function otherMedicines(found) {
  const printed = new Set(found.filter((f) => SHEET_GROUPS.includes(f.audience)).map((f) => f.id));
  const genes = (state) => data.medicines.flatMap((m) => m.genes).filter((g) => g.state === state && !closed.has(g.id) && !printed.has(g.id)).map((g) => g.gene);
  const named = (...states) => data.medicines.filter((m) => states.includes(m.state) && !(m.state === "matters" && m.genes.some((g) => printed.has(g.id)))).map((m) => term(m.name));
  const unread = genes("not_read");
  // A medicine whose advice has its own sentence (`medicine_notes`) is not in the list of advice.
  const own = new Map(data.medicines.filter((m) => m.state === "advice" && M.medicine_notes[m.name]).map((m) => [term(m.name), M.medicine_notes[m.name]]));
  const lists = { not_read: unread, partly: genes("partly").filter((gene) => !unread.includes(gene)), apart: named("matters", "note"), advice: named("advice").filter((name) => !own.has(name)), no_change: named("no_change"), no_recommendation: named("no_recommendation"), no_guideline: named("no_guideline") };
  const title = (state) => M.sheet_medicine_lists[state] ?? M.medicine_states[state].replace(/^./, (first) => first.toUpperCase());
  const told = Object.entries(lists).filter(([, names]) => names.length).map(([state, names]) => labelled(title(state), [...new Set(names)].sort((a, b) => a.localeCompare(b, lang)).join(", ")));
  return [...told, ...[...own].map(([name, note]) => labelled(name, note))];
}

// The tests people ask about, what was not checked at all first; a reason that holds for every
// line of a part, or for the whole run, is said once, above them.
const RUN_REASONS = ["no_screen", "unrecorded"];
function sheetTests() {
  const tests = data.checks.familiar.filter((c) => !closed.has(c.id));
  return ["not_checked", "partly", "checked"].flatMap((state) => {
    const own = tests.filter((c) => c.state === state);
    if (!own.length) return [];
    const name = (c) => `${c.names[lang][0]} (${geneList(c.genes)})`;
    if (state === "checked") return [el("h3", "", M.sheet_tests[state]), el("p", "", own.map(name).join("; "))];
    const shared = Object.keys(M.check_reasons).filter((reason) => (RUN_REASONS.includes(reason)
      ? own.some((c) => c.reasons[reason]) : own.every((c) => c.reasons[reason]?.length === c.genes.length)));
    const box = el("ul");
    box.append(...own.map((c) => {
      const why = Object.entries(c.reasons).filter(([reason]) => !shared.includes(reason)).map(([reason, genes]) => unreadText(c, reason, genes)).join("; ");
      return el("li", "", `${name(c)}${why && `: ${why}`}. ${t("check_better")}: ${c.better[lang]}`);
    }));
    const said = shared.length ? [el("p", "", t("sheet_shared", { reasons: shared.map((reason) => M.check_reasons[reason]).join("; ") }))] : [];
    return [el("h3", "", M.sheet_tests[state]), ...said, box];
  });
}

// What this page leaves out, by kind and count; of the closed topic only that it is never here.
function leftOut() {
  const usual = new Set(data.views[data.default].findings);
  const loosest = data.views["low|conflicting|"];
  const all = openly(loosest.findings);
  const weaker = all.filter((f) => SHEET_GROUPS.includes(f.audience) && !usual.has(f.id));
  const misread = weaker.filter((f) => (f.reliability.level ?? f.gene_call?.level) === "low");
  const others = all.filter((f) => f.audience === "interest");
  const scores = others.filter((f) => f.claim?.type === "pgs");
  const apart = (list) => list.filter((x) => !closed.has(x.id)).length;
  const own = (counts, share) => (counts ?? 0) - (share ?? 0);
  const counts = {
    misread: misread.length,
    doubtful: weaker.length - misread.length,
    unread: own(loosest.unassessed.total, loosest.closed.unassessed.total),
    unchecked: apart(data.weak),
    watched: apart(data.screened.watch),
    folded: all.filter((f) => f.audience === "typical").length + apart(data.screened.normal) + apart(data.excluded),
    scores: scores.length,
    interest: others.length - scores.length,
    research: ["research_association", "unassessed:research_association"].reduce((n, key) => n + own(loosest.hidden[key], loosest.closed.hidden[key]), 0),
  };
  const kinds = Object.entries(counts).filter(([, n]) => n).map(([kind, n]) => `${M.sheet_kinds[kind]}: ${number(n)}`);
  return [el("h3", "", t("sheet_left_out")), ...(kinds.length ? [el("p", "", t("sheet_left_out_kinds", { kinds: kinds.join("; ") }))] : []), el("p", "", t("sheet_closed"))];
}

function renderSheet() {
  const print = el("button", "chip", t("sheet_print"));
  print.type = "button";
  print.addEventListener("click", () => window.print());
  document.getElementById("sheet-send").replaceChildren(el("div", "", t("sheet_send")), print, el("div", "", t("sheet_headers")));
  document.getElementById("sheet-title").textContent = t("sheet_title");
  document.getElementById("sheet-about").textContent = t("sheet_about");
  const found = openly(data.views[data.default].findings);
  document.getElementById("sheet").replaceChildren(
    ...SHEET_GROUPS.flatMap((name) => [
      ...sheetPart(M.sheet_groups[name], found.filter((f) => f.audience === name).map(sheetResult), t("sheet_empty")),
      ...(name === "prescriber" ? otherMedicines(found) : []),
    ]),
    ...sheetTests(),
    el("p", "", t("checks_unseen_always")),
    ...leftOut(),
  );
}

TABS.sheet = { render: renderSheet, controls: [] };
