// --- the Changes tab ------------------------------------------------------------------------

const changes = data.changes;
// Each change kind's cell class, in the order the table sorts them; `M.kinds` holds its cell and chip.
const KINDS = bare({ entered: "up", left: "down", level: "mid", new: "mid", gone: "mid", details: "mid", publications: "mid" });
// Run inputs (in a cause), refreshed sources (in the banner) and the update check's
// sources, by their names; a name in `NAMED` is a message's key.
const NAMED = ["cause_analyser", "cause_genotype", "cause_reference", "clinvar_citations"];
const SOURCES = bare({
  clinvar38: "ClinVar",
  clinvar: "ClinVar",
  clinvar_citations: "clinvar_citations",
  gene_validity: "ClinGen",
  clingen: "ClinGen",
  clingen_dosage: "ClinGen dosage",
  gencc: "GenCC",
  cgd: "CGD",
  faf: "gnomAD FAF",
  "pgx.cpic": "CPIC",
  cpic: "CPIC",
  "pgx.pharmgkb": "ClinPGx",
  pharmgkb: "ClinPGx",
  "pgx.positions": "PharmCAT",
  gwas: "GWAS Catalog",
  vep: "VEP",
  medlineplus: "MedlinePlus",
  litvar: "LitVar",
  pharmcat: "PharmCAT",
  ipd_imgt_hla: "IPD-IMGT/HLA",
  panelapp: "PanelApp",
  ensembl_vep: "Ensembl VEP",
  haplogrep3: "Haplogrep3",
  pgs_catalog: "PGS Catalog",
  gnomad: "gnomAD",
});
const sourceName = (name) => (NAMED.includes(SOURCES[name] || name) ? t(SOURCES[name] || name) : SOURCES[name] || name);
const tab = {
  base: changes.default_base,
  tier: "first",
  kind: "",
  topic: "",
  cause: "",
  sort: null,
  descending: false,
  open: new Set(),
};

function causeGroup(cause) {
  const own = bare({ analyser: "cause_analyser", genotype: "cause_genotype", reference: "cause_reference" })[cause];
  if (own) return own;
  const input = cause.replace(/^source:/, "").split("@")[0];
  return SOURCES[input] || input;
}

function causeText(cause) {
  const release = cause.startsWith("source:") ? cause.split("@").slice(1).join("@") : "";
  const name = sourceName(causeGroup(cause));
  return release ? `${name} ${iso(release)}` : name;
}

function validityText(side, source) {
  if (side === null) return "—";
  const own = side.source_level ? ` (${graded(side.source_level, source)})` : "";
  return `${level(side.validity)}${own}`;
}

function reliabilityText(row) {
  const before = row.before && row.before.level;
  const after = row.after && row.after.level;
  if (row.before && row.after && before !== after) return `${level(before)} → ${level(after)}`;
  return level(after || before || null);
}

function marker(row) {
  return row.marker.rsid || row.marker.grch38 || t("gene_level");
}

function dated(row, name) {
  return row.dates ? day(row.dates, name, "≤") : "—";
}

// The table's columns: a title and a cell's text, which is also what a click sorts by.
const COLUMNS = [
  ["change", (row, kind) => M.kinds[kind][0]],
  ["gene", (row) => `${row.gene || t("no_gene")} · ${marker(row)}`],
  ["topic", (row) => M.topics[row.topic] || row.topic || "—"],
  ["validity", (row) => `${validityText(row.before, row.source)} → ${validityText(row.after, row.source)}`],
  ["reliability", reliabilityText],
  ["cause", (row) => row.causes.map(causeText).join("; ") || "—"],
  ["found", (row) => dated(row, "first_found")],
  ["changed", (row) => dated(row, "last_changed")],
  ["assessed", (row) => dated(row, "assessment_changed")],
];

function pubmed(pmid) {
  const a = el("a", "", `PMID ${pmid}`);
  a.href = PUBMED + pmid;
  a.target = "_blank";
  a.rel = "noopener noreferrer";
  return a;
}

function links(label, pmids) {
  const span = labelled(label);
  pmids.forEach((pmid, i) => span.append(...(i ? [", "] : []), pubmed(pmid)));
  return span;
}

function sideValue(side, name, source) {
  const value = side === null ? null : side[name];
  if (value === null || value === undefined) return "—";
  if (name === "validity" || name === "level") return level(value);
  if (name === "actionable") return t(value ? "yes" : "no");
  if (name === "kind") return M.statement_kinds[value] || value;
  if (name === "source_level") return graded(value, source);
  if (name === "reason") return said(value);
  return String(value);
}

function expanded(row) {
  const box = el("div", "open");
  if (row.fields.length) {
    const fields = el("ul");
    for (const name of row.fields) {
      const text = `${sideValue(row.before, name, row.source)} → ${sideValue(row.after, name, row.source)}`;
      fields.append(el("li", "", `${M.fields[name] || name}: ${text}`));
    }
    box.append(el("b", "", t("what_changed")), fields);
  } else if (!row.before || !row.after) {
    box.append(el("span", "", t(row.before ? "statement_gone" : "statement_new")));
  }
  box.append(...heldBack(row));
  const timeline = el("ul");
  for (const h of row.history) {
    const parts = h.kind === null
      ? [t("none")]
      : [M.statement_kinds[h.kind] || h.kind, t("history_evidence", { level: level(h.validity) }), t("history_genotype", { level: level(h.level) })];
    timeline.append(el("li", "", `${h.date} (${h.run}): ${parts.join(", ")}`));
  }
  box.append(el("b", "", t("history")), timeline);
  const before = row.before && row.before.source_version;
  const after = row.after && row.after.source_version;
  const version = before && after && before !== after ? `${before} → ${after}` : after || before || "—";
  box.append(labelled(t("source"), t("source_version", { source: row.source || "—", id: row.id, version })));
  if (row.causes.length) box.append(labelled(M.columns.cause, row.causes.map(causeText).join("; ")));
  if (row.publications.new.length) box.append(links(t("new_articles"), row.publications.new));
  if (row.publications.attached_by_lab.length) {
    box.append(links(t("attached_by_lab"), row.publications.attached_by_lab));
  }
  if (row.dates) box.append(labelled(t("dates"), datesText(row.dates)));
  return box;
}

function chipGroup(label, options, key) {
  const group = el("div", "group");
  group.append(el("span", "", label));
  for (const [value, text] of options) {
    const chip = el("button", tab[key] === value ? "chip on" : "chip", text);
    chip.type = "button";
    chip.addEventListener("click", () => {
      tab[key] = value;
      if (key === "tier") state.chosen = true;
      renderChanges();
      writeHash();
    });
    group.append(chip);
  }
  return group;
}

function present(values, selected, order) {
  const found = new Set(values);
  if (selected) found.add(selected);
  return [...found].sort((a, b) => order(a) - order(b) || a.localeCompare(b, lang));
}

// The head: the two runs by their dates (their ids in tooltips) and the source versions
// that differ between them.
function renderHead(compared) {
  const head = document.getElementById("changes-head");
  // The source versions that differ lead; the two run dates follow, their ids as tooltips.
  const differ = (compared ? compared.sources : []).map((s) => `${sourceName(s.name)} ${iso(s.before)} → ${iso(s.after)}`);
  head.replaceChildren(...(differ.length ? [el("div", "", t("sources_differ", { sources: differ.join(", ") }))] : []));
  const update = el("span", "", t("update_head", { date: changes.date || "—" }));
  update.setAttribute("title", changes.run);
  head.append(update);
  if (!compared) return;
  const select = el("select");
  select.setAttribute("aria-label", t("compared_label"));
  select.setAttribute("title", tab.base);
  for (const [run, base] of Object.entries(changes.bases)) {
    const option = el("option", "", `${base.date} · ${t(base.refresh ? "base_refresh" : "base_run")}`);
    option.setAttribute("title", run);
    option.value = run;
    option.selected = run === tab.base;
    select.append(option);
  }
  select.addEventListener("change", () => {
    tab.base = select.value;
    tab.open.clear();
    renderChanges();
  });
  head.append(t("compared_with"), select);
}

// The update check's age is computed here, when the page is viewed: a check that stopped
// after the page was written still shows as stale. A demo lab has no check, and no block.
function renderCheck() {
  const box = document.getElementById("check");
  const info = changes.check;
  if (!info) {
    box.replaceChildren();
    return;
  }
  const ran = info.ran_at ? Date.parse(info.ran_at) : NaN;
  const days = Number.isNaN(ran) ? null : Math.max(0, Math.floor((Date.now() - ran) / 86400000));
  const notes = [];
  if (days === null || days > info.stale_days) {
    const warning = el("div", "banner");
    warning.append(
      el("b", "", days === null ? t("check_never") : t("check_stale", { n: days })),
      t("check_unknown"),
    );
    notes.push(warning);
  } else {
    const named = (items) => items.map((s) => `${sourceName(s.name)} ${s.upstream}`).join(", ");
    const line = el("div", "note");
    line.textContent = t("check_ran", { n: days }) +
      (info.newer.length ? t("check_newer", { sources: named(info.newer) }) : t("check_none_newer"));
    notes.push(line);
  }
  if (info.failed.length && days !== null) {
    const unchecked = el("div", "note");
    unchecked.textContent = t("check_failed", { sources: info.failed.map((name) => sourceName(name)).join(", ") });
    notes.push(unchecked);
  }
  box.replaceChildren(...notes);
}

function renderChanges() {
  const compared = changes.bases[tab.base];
  renderHead(compared);
  renderCheck();
  document.getElementById("topic-line").textContent = topicOpen ? "" : t("topic_line");
  const banner = document.getElementById("banner");
  banner.replaceChildren(
    ...changes.failed.map((source) => {
      const box = el("div", "banner");
      const since = source.before ? t("since_old", { version: source.before }) : t("since_previous");
      box.append(
        el("b", "", t("not_updated", { source: sourceName(source.name) })),
        t("not_updated_detail", { since }),
      );
      return box;
    }),
  );
  const note = document.getElementById("no-base");
  note.textContent = compared ? "" : t("no_base");
  const table = document.getElementById("changes");
  const chipsBox = document.getElementById("change-chips");
  const research = document.getElementById("research");
  table.hidden = chipsBox.hidden = !compared;
  research.textContent = "";
  if (!compared) return;

  const kinds = compared.views[`${state.reliability}|${state.validity}`];
  const kindOrder = (kind) => Object.keys(KINDS).indexOf(kind);
  const rows = Object.values(compared.rows).filter((row) => shows(row.id)).map(whole);
  const first = rows.filter((row) => changes.first_tier.includes(kinds[row.id]));
  // Thresholds no one chose that keep no change, where the loosest keep some: all of them.
  const loosest = compared.views[`${SCALES.reliability[0]}|${SCALES.validity[0]}`];
  if (!state.chosen && !first.length && rows.some((row) => changes.first_tier.includes(loosest[row.id]))) {
    tab.tier = "all";
    note.textContent = t("below_thresholds", { n: rows.length, count: number(rows.length) });
  }
  const tiered = tab.tier === "first" ? first : rows;
  const shown = tiered.filter(
    (row) =>
      (!tab.kind || kinds[row.id] === tab.kind) &&
      (!tab.topic || row.topic === tab.topic) &&
      (!tab.cause || row.causes.some((cause) => causeGroup(cause) === tab.cause)),
  );
  const topics = Object.keys(M.topics);
  chipsBox.replaceChildren(
    chipGroup(t("chip_level"), [["first", t("tier_first", { n: first.length })], ["all", t("tier_all", { n: rows.length })]], "tier"),
    chipGroup(M.columns.change, [["", t("chip_all")], ...present(tiered.map((row) => kinds[row.id]), tab.kind, kindOrder).map((k) => [k, M.kinds[k][1]])], "kind"),
    chipGroup(M.columns.topic, [["", t("chip_all")], ...present(tiered.map((row) => row.topic || ""), tab.topic, (name) => topics.indexOf(name)).filter((name) => name).map((name) => [name, M.topics[name] || name])], "topic"),
    chipGroup(M.columns.cause, [["", t("chip_all")], ...present(tiered.flatMap((row) => row.causes.map(causeGroup)), tab.cause, () => 0).map((c) => [c, sourceName(c)])], "cause"),
  );

  const cells = (row) => COLUMNS.map(([, text]) => text(row, kinds[row.id]));
  if (tab.sort === null) {
    shown.sort((a, b) => kindOrder(kinds[a.id]) - kindOrder(kinds[b.id]));
  } else {
    const sign = tab.descending ? -1 : 1;
    shown.sort((a, b) => sign * cells(a)[tab.sort].localeCompare(cells(b)[tab.sort], lang));
  }
  const header = el("tr");
  COLUMNS.forEach(([title], i) => {
    const arrow = tab.sort === i ? (tab.descending ? " ▼" : " ▲") : "";
    const th = el("th", "", M.columns[title] + arrow);
    th.addEventListener("click", () => {
      tab.descending = tab.sort === i && !tab.descending;
      tab.sort = i;
      renderChanges();
    });
    header.append(th);
  });
  const head = el("thead");
  head.append(header);
  const body = el("tbody");
  for (const row of shown) {
    const line = el("tr", "line");
    cells(row).forEach((text, i) => {
      const className = i === 0 ? KINDS[kinds[row.id]] : i >= 6 ? "date" : "";
      line.append(el("td", className, text));
    });
    line.addEventListener("click", () => {
      if (tab.open.has(row.id)) tab.open.delete(row.id);
      else tab.open.add(row.id);
      renderChanges();
    });
    body.append(line);
    if (tab.open.has(row.id)) {
      const more = el("tr");
      const cell = el("td");
      cell.colSpan = COLUMNS.length;
      cell.append(expanded(row));
      more.append(cell);
      body.append(more);
    }
  }
  if (!shown.length) {
    const none = el("tr");
    const cell = el("td", "note", t("no_changes"));
    cell.colSpan = COLUMNS.length;
    none.append(cell);
    body.append(none);
  }
  table.replaceChildren(head, body);

  const counted = compared.research.map((r) => ({ ...r, count: r.count - (topicOpen ? 0 : r.closed) })).filter((r) => r.count);
  if (counted.length) {
    const counts = counted.map((r) => {
      const why = r.causes.map(causeText).join("; ") || t("no_cause");
      return `${M.kinds[r.kind][1]} — ${r.count} (${why})`;
    });
    research.textContent = t("research_counts", { counts: counts.join(", ") });
  }
}

TABS.changes = { render: renderChanges, controls: ["matrix"] };
