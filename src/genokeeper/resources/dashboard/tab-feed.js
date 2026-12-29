// --- the Results tab ------------------------------------------------------------------------

function reasonText(reason) {
  const unassessed = reason.startsWith("unassessed:");
  const [name, threshold] = reason.replace(/^unassessed:/, "").split(":");
  const level = M.levels[threshold] ? M.levels[threshold][0] : threshold;
  const key = bare({
    reliability_below: "reliability_below",
    validity_below: "validity_below",
    topic: "other_topics",
    research_association: "research_hidden",
  })[name];
  if (key === undefined) return reason;
  const text = t(key, { level });
  return unassessed ? t("unknown_genotype", { text }) : text;
}

// The pair fewest steps from the current one whose view of `topic` shows rows (the looser on
// a tie): its thresholds, its count and the labels of the thresholds that differ; or null.
function nearest(topic) {
  const steps = (r, v) => Math.abs(SCALES.reliability.indexOf(r) - SCALES.reliability.indexOf(state.reliability)) +
    Math.abs(SCALES.validity.indexOf(v) - SCALES.validity.indexOf(state.validity));
  const pairs = SCALES.reliability.flatMap((r) => SCALES.validity.map((v) => ({ r, v, n: count(`${r}|${v}|${topic}`) })));
  const best = pairs.filter((p) => p.n).sort((a, b) => steps(a.r, a.v) - steps(b.r, b.v))[0];
  if (!best) return null;
  const where = joined(best.r === state.reliability ? null : M.matrix_rows[best.r], best.v === state.validity ? null : M.matrix_columns[best.v]);
  return { ...best, n: number(best.n), where };
}

// `ids` by their topic, in the catalog's order of topics, each topic once.
function byTopic(ids) {
  const groups = new Map(Object.keys(M.topics).map((name) => [name, []]));
  for (const id of ids) {
    const name = data.items[id].topic;
    if (!groups.has(name)) groups.set(name, []);
    groups.get(name).push(id);
  }
  return [...groups].filter(([, list]) => list.length);
}

function chips() {
  const present = new Set(Object.values(data.items).filter((f) => shows(f.id)).map((f) => f.topic));
  const known = Object.keys(M.topics).filter((name) => present.has(name));
  const box = document.getElementById("chips");
  box.replaceChildren();
  for (const name of ["", ...known, ...[...present].filter((name) => !(name in M.topics))]) {
    const label = name ? M.topics[name] || name : t("all_topics");
    // A topic with no row at this cell says where its nearest rows are, and moves there.
    const near = count(`${state.reliability}|${state.validity}|${name}`) ? null : nearest(name);
    const chip = el("button", name === state.topic ? "chip on" : "chip", near ? t("chip_empty", { topic: label, ...near }) : label);
    chip.type = "button";
    chip.addEventListener("click", () => {
      Object.assign(state, { topic: name }, near && { reliability: near.r, validity: near.v });
      render();
      writeHash();
    });
    box.append(chip);
  }
}

function labelledItem(label, ...texts) {
  const item = el("li");
  item.append(`${label}: `, ...texts.map((text) => el("span", "", text)));
  return item;
}

// The run's flagged non-findings (`genokeeper.dashboard._excluded`): a screening result
// that rules something out, each with the test that would confirm it.
function renderExcluded() {
  const box = document.getElementById("excluded");
  const list = el("ul");
  const excluded = data.excluded.filter((x) => shows(x.id));
  const aside = topicOpen ? "" : t("topic_aside");
  for (const x of excluded) list.append(labelledItem(x.gene || t("no_gene"), x.wording, `; ${t("confirm_by")}: `, x.confirm));
  if (!excluded.length) list.append(el("li", "", t("no_exclusions") + aside));
  box.replaceChildren(el("b", "", t("excluded")), list);
}

// The run's other stage-3 watch items and non-findings (`genokeeper.dashboard._screened`),
// which the feed never holds: a watch item is neither normal nor a finding, so each kind is
// its own list.
function renderScreened() {
  const box = document.getElementById("screened");
  box.replaceChildren();
  const aside = topicOpen ? "" : t("topic_aside");
  for (const [kind, heading] of [["watch", "screened_watch"], ["normal", "screened_normal"]]) {
    const list = el("ul");
    const screened = data.screened[kind].filter((x) => shows(x.id));
    for (const x of screened) {
      const item = x.wording === null ? el("li", "", x.label) : labelledItem(x.label, x.wording);
      // A watch item's explanation, written as one (`genokeeper.explain.WATCH_NOTE`).
      const e = explained(x);
      if (e) item.append(el("div", "", e.text), el("span", "note", t("written_by", { model: e.model, cites: e.cites.join(", ") })));
      list.append(item);
    }
    if (!screened.length) list.append(el("li", "", t("none_in_run") + aside));
    box.append(el("b", "", t(heading)), list);
  }
}

// What a reader would act on or ask about: ClinVar and predicted findings, a non-typical drug
// or carrier result, a score in the top or bottom decile (but none for a blood test, whose
// result it is not); never a trait or ancestry (the haplogroups' topic).
const HANDFUL = 5;
function standsOut(f) {
  const claim = f.claim || {};
  if (f.typical || f.kind !== "finding" || ["traits", "ancestry"].includes(f.topic)) return false;
  if (claim.type === "pgs") return !claim.lab_test && [1, 10].includes(f.effect?.score?.decile);
  // Every non-typical result under risks (APOE, a repeat, a deletion) is one a reader asks about.
  return ["clinvar_germline", "predicted_variant"].includes(claim.type) || ["risks", "drugs", "carrier"].includes(f.topic);
}

// The closed topic's card, the same on every page: while closed it says nothing of what was
// found; opened, it holds the topic's rows.
const toggle = document.getElementById("topic-toggle");
function setTopic(open) {
  topicOpen = open;
  matched.search = null; // the counts kept for the other state
  render();
}
toggle.addEventListener("click", () => setTopic(!topicOpen));
// The topic never prints.
window.addEventListener("beforeprint", () => setTopic(false));
function renderTopic(rows) {
  document.getElementById("topic-title").textContent = t(topicOpen ? "topic_opened" : "topic_closed");
  document.getElementById("topic-about").textContent = t("topic_about");
  toggle.textContent = t(topicOpen ? "topic_close" : "topic_open");
  toggle.setAttribute("aria-expanded", String(topicOpen));
  document.getElementById("topic").replaceChildren(...(!topicOpen || rows.length ? rows : [el("p", "note", t("topic_empty"))]));
}

function renderFeed() {
  const view = data.views[`${state.reliability}|${state.validity}|${state.topic}`];
  chips();

  const shown = searched(view);
  const total = Object.keys(data.items).filter(shows).length;
  document.getElementById("count").textContent = t("count", { shown: number(shown.length), n: total, total: number(total) });
  // Typical results (`typical`) fold into one line per topic, open while a search runs; the
  // others are named by topic above the feed, each opening its row.
  const rows = new Map(shown.map((id) => [id, row(data.items[id])]));
  const standing = shown.filter((id) => !data.items[id].typical);
  renderTopic(shown.filter((id) => closed.has(id)).map((id) => rows.get(id)));
  const folds = byTopic(shown.filter((id) => data.items[id].typical && !closed.has(id))).map(([name, ids]) => {
    const fold = el("details", "fold");
    fold.open = Boolean(state.search);
    fold.append(el("summary", "", t("typical", { n: ids.length, topic: M.topics[name] || name })), ...ids.map((id) => rows.get(id)));
    return fold;
  });
  document.getElementById("feed").replaceChildren(...standing.filter((id) => !closed.has(id)).map((id) => rows.get(id)), ...folds);
  const out = document.getElementById("stands-out");
  const outstanding = standing.filter((id) => standsOut(data.items[id]));
  out.replaceChildren(...(outstanding.length ? [el("b", "", t("stands_out"))] : []));
  for (const [name, ids] of byTopic(outstanding)) {
    const line = el("div", "", `${M.topics[name] || name}: `);
    const labels = new Map();
    for (const id of ids) {
      const label = data.items[id].gene || headline(data.items[id]);
      if (!labels.has(label)) labels.set(label, id);
    }
    for (const [i, [label, id]] of [...labels].slice(0, HANDFUL).entries()) {
      const link = el("button", "link", label);
      link.type = "button";
      link.addEventListener("click", () => {
        rows.get(id).open = true;
        rows.get(id).scrollIntoView?.();
      });
      line.append(...(i ? [", "] : []), link);
    }
    if (labels.size > HANDFUL) {
      const more = el("button", "link", t("more", { n: labels.size - HANDFUL }));
      more.type = "button";
      more.addEventListener("click", () => {
        state.topic = name;
        render();
        writeHash();
      });
      line.append(" ", more);
    }
    out.append(line);
  }
  renderExcluded();
  renderScreened();

  // One clause per reason, the research layer's with or without a genotype as one.
  const hidden = new Map();
  for (const [reason, n] of Object.entries(less(view.hidden, view.closed.hidden))) {
    const text = reason.endsWith("research_association") ? reasonText("research_association") : reasonText(reason);
    hidden.set(text, (hidden.get(text) || 0) + n);
  }
  const unmatched = view.findings.filter(shows).length - shown.length;
  if (unmatched) hidden.set(t("unmatched"), unmatched);
  const note = document.getElementById("hidden");
  note.replaceChildren();
  if (hidden.size) {
    const count = number([...hidden.values()].reduce((sum, n) => sum + n, 0));
    const list = el("ul");
    for (const [text, n] of hidden) list.append(el("li", "", `${number(n)} ${text}`));
    note.append(t("hidden", { count, how: t(unmatched ? "pick_cell_or_search" : "pick_cell") }), list);
  }

  const unassessed = document.getElementById("unassessed");
  unassessed.replaceChildren();
  const { total: sites, by_gene: genes } = less(view.unassessed, view.closed.unassessed);
  if (sites) {
    const list = el("ul");
    for (const [gene, entry] of Object.entries(genes).filter(([, entry]) => entry.sites)) {
      const reasons = Object.entries(entry.reasons).map(([reason, n]) => `${reason} (${n})`);
      list.append(el("li", "", `${gene || t("no_gene")}: ${entry.sites}; ${reasons.join("; ")}`));
    }
    unassessed.append(
      el("b", "", t("unassessed", { n: sites })),
      list,
    );
  }

  // What the run never looked at (`genokeeper.carrier`'s lists), so no absence reads as
  // "not a carrier".
  const uncovered = document.getElementById("not-covered");
  uncovered.replaceChildren();
  if (state.topic === "carrier") {
    const all = el("ul");
    for (const text of data.not_covered[lang].all) all.append(el("li", "", text));
    const genes = el("ul");
    for (const [gene, text] of Object.entries(data.not_covered[lang].genes)) genes.append(el("li", "", `${gene}: ${text}`));
    uncovered.append(
      el("b", "", t("not_checked")),
      all,
      el("b", "", t("uncovered_genes")),
      genes,
    );
  }
}

TABS.feed = { render: renderFeed, search: true };
