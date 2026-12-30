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
  if (state.group) {
    const chip = el("button", "chip on", `${t(GROUPS[state.group])} ×`);
    chip.type = "button";
    chip.addEventListener("click", () => choose({ group: "" }));
    box.append(chip);
  }
}

function choose(change) {
  Object.assign(state, change);
  search.value = state.search;
  render();
  writeHash();
}

// Whom each result is for (`genokeeper.labels.Audience`): four groups above the matrix, which
// follow its thresholds and no other filter, so each count is the list its button opens.
// The first two show their first rows; the others say how many, by topic.
const GROUPS = bare({ doctor: "for_doctor", prescriber: "for_prescriber", family: "for_family", interest: "for_interest" });
const LISTED = ["doctor", "prescriber"];
const HANDFUL = 5;
function renderGroups() {
  const box = document.getElementById("groups");
  const view = data.views[`${state.reliability}|${state.validity}|`].findings.filter(shows);
  const held = Object.keys(GROUPS).map((name) => [name, view.filter((id) => data.items[id].audience === name)]);
  const line = held.map(([name, ids]) => `${t(GROUPS[name])}: ${number(ids.length)}`).join(" · ");
  box.replaceChildren(el("summary", "", line), ...held.map(([name, ids]) => {
    const group = el("section", "audience");
    group.append(el("h2", "", `${t(GROUPS[name])}: ${number(ids.length)}`));
    if (!ids.length) group.append(el("p", "note", t(name === "family" ? "group_empty_family" : "group_empty", { aside: topicOpen ? "" : t("topic_aside") })));
    else if (LISTED.includes(name)) group.append(...ids.slice(0, HANDFUL).map((id) => row(item(id))));
    else group.append(el("p", "note", byTopic(ids).map(([topic, list]) => `${M.topics[topic] || topic}: ${number(list.length)}`).join(", ")));
    if (ids.length > (LISTED.includes(name) ? HANDFUL : 0)) {
      const all = el("button", "link", t("group_all", { n: ids.length, count: number(ids.length) }));
      all.type = "button";
      all.addEventListener("click", () => {
        choose({ group: name, topic: "", search: "" });
        document.getElementById("count").scrollIntoView?.();
      });
      group.append(all);
    }
    return group;
  }));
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
  const excluded = data.excluded.filter((x) => shows(x.id)).map(whole);
  const aside = topicOpen ? "" : t("topic_aside");
  for (const x of excluded) {
    const item = labelledItem(x.gene || t("no_gene"), said(x.wording), `; ${t("confirm_by")}: `, said(x.confirm));
    item.append(...heldBack(x));
    list.append(item);
  }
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
    const screened = data.screened[kind].filter((x) => shows(x.id)).map(whole);
    for (const x of screened) {
      const item = x.wording === null ? el("li", "", x.label) : labelledItem(x.label, said(x.wording));
      // A watch item's explanation, written as one (`genokeeper.explain.WATCH_NOTE`).
      const e = explained(x);
      if (e) item.append(el("div", "", e.text), el("span", "note", t("written_by", { model: e.model, cites: e.cites.join(", ") })));
      item.append(...heldBack(x));
      list.append(item);
    }
    if (!screened.length) list.append(el("li", "", t("none_in_run") + aside));
    box.append(el("b", "", t(heading)), list);
  }
}

// The section "Weak or unchecked" (`genokeeper.weak`), closed until the reader opens it. Its
// lines stand under why they are weak (`weak_groups`, each heading one sentence): what a line
// is worth reads before its value, and a reason that thirty lines share is said once. A
// score's own reason, in the source's words, is folded. The lines are not findings, so only
// the search and the closed topic narrow them.
function weakLine(x) {
  const line = el("li");
  const id = x.score ? ` (${x.id.split(":").pop()})` : "";
  const value = x.disputed ? `${M.sheet_copies[x.dosage]}. ${said(x.disputed)}`
    : x.score ? joined(percentile(x), x.part && t("weak_part", { share: percent(x.part) }))
    : x.sizes ? t("weak_repeats", { sizes: x.sizes.map(({ repeats, ci: [low, high] }) => (low === high ? repeats : `${repeats} (${low}–${high})`)).join(", ") })
    : x.copies ? t("weak_copies", { n: x.copies.join(", ") })
    : x.family ? t("weak_insertion", x)
    : x.drugs ? t("drug_response", { drugs: x.drugs.map(term).join(", ") })
    : x.class ? `${term(readable(x.class.condition))}: ${graded(x.class.level)}`
    : x.blood ? joined(x.blood.phenotype, x.blood.genotype) + (x.partly ? `; ${t("weak_blood_partly")}` : "")
    : t("mitomap_level", { level: percent(x.level) });
  line.append(el("b", "", `${term(x.name)}${id}`), ": ", el("span", "", value));
  const test = M.better_tests[x.trait_efo] ?? (x.group === "lab_test" ? t("weak_lab_test", { name: term(x.name) }) : term(x.test));
  if (test) line.append(" · ", labelled(t("better_test"), test));
  if (x.why) {
    const why = el("details");
    why.append(el("summary", "", t("weak_why")), el("div", "", said(x.why)));
    line.append(why);
  }
  line.append(...heldBack(x));
  return line;
}

// The lines the search and the closed topic leave, each with its record.
function weakLines() {
  const q = state.search.trim().toLowerCase();
  return data.weak.filter((x) => shows(x.id)).map(whole).map((x) => [x, weakLine(x)])
    .filter(([x, line]) => `${x.name}\n${line.textContent}`.toLowerCase().includes(q));
}

// The list's one line on the disputed results, which opens the section that holds them. While
// the topic is closed it neither counts the topic's nor hints at them: its aside is the same
// on every page, and with nothing else to count there is no line.
function renderDisputed(lines) {
  const n = lines.filter(([x]) => x.disputed).length;
  const open = el("button", "link", n ? t("disputed", { n, aside: topicOpen ? "" : t("topic_aside") }) : "");
  open.type = "button";
  open.addEventListener("click", () => {
    const section = document.getElementById("weak");
    section.open = true;
    section.scrollIntoView();
  });
  document.getElementById("disputed").replaceChildren(...(n ? [open] : []));
}

function renderWeak() {
  const lines = weakLines();
  renderDisputed(lines);
  const parts = Object.entries(M.weak_groups).map(([name, heading]) => [heading, lines.filter(([x]) => x.group === name).map(([, line]) => line)]);
  document.getElementById("weak").replaceChildren(
    el("summary", "", t("weak", { n: number(lines.length), aside: topicOpen ? "" : t("topic_aside") })),
    el("p", "", t("weak_about")),
    ...parts.filter(([, list]) => list.length).flatMap(([heading, list]) => {
      const box = el("ul");
      box.append(...list);
      return [el("b", "", `${heading}: ${number(list.length)}`), box];
    }),
  );
}

// The closed topic's card, the same on every page: while closed it says nothing of what was
// found; opened, it holds the topic's rows.
const toggle = document.getElementById("topic-toggle");
function setTopic(open) {
  topicOpen = open;
  revealed.clear();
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
  renderGroups();

  const shown = searched(view);
  const total = Object.keys(data.items).filter(shows).length;
  document.getElementById("count").textContent = t("count", { shown: number(shown.length), n: total, total: number(total) });
  // Typical results (`typical`) fold into one line per topic, open while a search runs.
  const rows = new Map(shown.map((id) => [id, row(item(id))]));
  const standing = shown.filter((id) => !data.items[id].typical);
  const apart = topicOpen ? weakLines().filter(([x]) => x.disputed && closed.has(x.id)).map(([, line]) => line) : [];
  const disputed = el("ul");
  disputed.append(...apart);
  renderTopic([...shown.filter((id) => closed.has(id)).map((id) => rows.get(id)), ...(apart.length ? [el("b", "", M.weak_groups.disputed), disputed] : [])]);
  const folds = byTopic(shown.filter((id) => data.items[id].typical && !closed.has(id))).map(([name, ids]) => {
    const fold = el("details", "fold");
    fold.open = Boolean(state.search);
    fold.append(el("summary", "", t("typical", { n: ids.length, topic: M.topics[name] || name })), ...ids.map((id) => rows.get(id)));
    return fold;
  });
  document.getElementById("feed").replaceChildren(...standing.filter((id) => !closed.has(id)).map((id) => rows.get(id)), ...folds);
  renderExcluded();
  renderScreened();
  renderWeak();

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
      const reasons = Object.entries(entry.reasons).map(([reason, n]) => `${said(reason)} (${n})`);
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

TABS.feed = { render: renderFeed, controls: ["search", "chips", "groups", "matrix"] };
