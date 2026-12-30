"use strict";
// The dashboard's script, first part: the data, the view and what every tab uses. The page
// inlines this file, each tab's `tab-<name>.js`, then `boot.js` as one script
// (`genokeeper.dashboard.script`). It looks the chosen view up in the page's data and builds
// the page with createElement and textContent; it never filters by level or topic, because
// `genokeeper.dashboard` embedded one query result per threshold pair and topic. The search
// box only narrows a view to the items whose embedded `search` string holds it. Every text is
// a message of `data.messages`, the catalog's in each language; `speak` picks one.

// Every table here and in the data has no prototype, so no lookup by a data string or a hash
// value (a topic, a cause, `#constructor=1`) finds an inherited name.
const bare = (value) => (value && typeof value === "object" && !Array.isArray(value) ? Object.assign(Object.create(null), value) : value);
const data = JSON.parse(document.getElementById("data").textContent, (key, value) => bare(value));
// The page's language, its messages and its number formats.
const M = bare({});
let lang, CARDINAL, ORDINAL, NUMBER, SHARE;
function speak(chosen) {
  lang = chosen;
  Object.assign(M, data.messages[lang]);
  CARDINAL = new Intl.PluralRules(lang);
  ORDINAL = new Intl.PluralRules(lang, { type: "ordinal" });
  NUMBER = new Intl.NumberFormat(lang);
  SHARE = new Intl.NumberFormat(lang, { style: "percent", maximumSignificantDigits: 2 });
}
// The reader's last choice, where the browser keeps one, else the language it was written for.
const CHOICE = "genokeeper-lang";
let remembered = null;
try {
  remembered = localStorage.getItem(CHOICE);
} catch {} // no storage: the choice lasts until the page is loaded again
speak(remembered in data.messages ? remembered : data.lang);
const number = (n) => NUMBER.format(n);

// The message `key` with its `{name}` placeholders filled from `params`, in one pass. A
// message with forms takes the one `rules` select for `params.n`, else its `other` (the
// catalog's Russian keeps its "many" form there).
function t(key, params = {}, rules = CARDINAL) {
  const message = M[key];
  const text = typeof message === "string" ? message : message[rules.select(params.n)] ?? message.other;
  return text.replace(/\{(\w+)\}/g, (_, name) => String(params[name]));
}

const SCALES = {
  reliability: ["low", "medium", "high"],
  validity: ["conflicting", "limited", "moderate", "strong"],
};

// The page's one URL: a PubMed link is this prefix and a PMID of digits only, which
// `genokeeper.history.read_publications` checked.
const PUBMED = "https://pubmed.ncbi.nlm.nih.gov/";
const CLINPGX = "https://www.clinpgx.org/clinicalAnnotation/";

const [reliability, validity, topic] = data.default.split("|");
// Each tab by its name: `render` draws its view, `controls` are those of the page's own
// (`CONTROLS` in `boot.js`) that it keeps.
const TABS = bare({});
// The one filter of every tab: a statement of the closed topic (`data.closed`) is in no row
// and no count until the reader opens it, which lasts until the page is loaded again.
const closed = new Set(data.closed);
let topicOpen = false;
const shows = (id) => topicOpen || !closed.has(id);
// What a record says of the closed topic beside something else is in its `behind`
// (`genokeeper.labels.aside`): every tab but the sheet asks for a record here, and has it
// whole once the topic, or that record alone (`revealed`), is opened.
const revealed = new Set();
const whole = (f) => (f.behind && (topicOpen || revealed.has(f.id)) ? { ...f, ...f.behind, behind: null, opened: f.behind } : f);
const item = (id) => whole(data.items[id]);
// The one line of a record with something held back: it names nothing, and opens the rest. Then
// the line says what was held back: the diseases, else the note that names them.
function heldBack(f) {
  if (f.opened?.names.length) return [el("div", "note", t("held_back_names", { names: f.opened.names.map(term).join(", ") }))];
  if (f.opened?.validity) return [el("div", "note", said(f.validity.reason))];
  if (!f.behind) return [];
  const line = el("div", "note", `${t("held_back")} `);
  const open = el("button", "link", t("held_back_open"));
  open.type = "button";
  open.addEventListener("click", () => {
    revealed.add(f.id);
    matched.search = null;
    redraw(render);
  });
  line.append(open);
  return [line];
}
// `counts` less the closed topic's `share` of them, a count that falls to 0 left out.
function less(counts, share) {
  if (topicOpen) return counts;
  const left = Object.entries(counts).map(([key, n]) => [key, typeof n === "number" ? n - (share?.[key] ?? 0) : less(n, share?.[key])]);
  return bare(Object.fromEntries(left.filter(([, n]) => n !== 0)));
}
// `chosen`: a hash or a tier chip set the Changes tab's thresholds or tier.
const state = { reliability, validity, topic, search: "", group: "", tab: "feed", chosen: false };

// A text stored in one language only is shown in it and marked with it (`lang`); the page's
// two languages are told apart by their letters.
function el(tag, className, text) {
  const node = document.createElement(tag);
  if (className) node.className = className;
  if (text !== undefined) {
    node.textContent = text;
    const own = /[а-яё]/i.test(text) ? "ru" : /[a-z]/i.test(text) ? "en" : lang;
    if (own !== lang) node.setAttribute("lang", own);
  }
  return node;
}

function labelled(label, ...rest) {
  const span = el("span");
  span.append(el("b", "", `${label}: `), ...rest.map((x) => (typeof x === "string" ? el("span", "", x) : x)));
  return span;
}

function contig(f) {
  return f.marker.grch38 === null ? null : f.marker.grch38.split(":")[0];
}

// A score stored since slice 3f shows its decile (one genome's score is less precise than
// its percentile); an older one its percentile.
function percentile(effect) {
  const score = (effect || {}).score;
  if (score && score.decile !== undefined && score.decile !== null) return t("decile", { n: score.decile }, ORDINAL);
  return score && score.percentile !== null ? t("percentile", { n: score.percentile }, ORDINAL) : t("no_percentile");
}

function percent(share) {
  return `${Math.round(100 * share)}%`;
}

// A source's English term in the page's language (`genokeeper.dashboard.names`); one without
// a translation stays as the source writes it.
const term = (text) => data.names[lang]?.[String(text).toLowerCase()] ?? text;

// The program's own notes in the page's language (`genokeeper.dashboard.notes`), the one with
// the most fixed text first: each `{}` is a value of the note, and one that ends in ": " begins another,
// so no note's first value takes it in ("not covered: XG is measurable on no ...").
const patterns = bare({});
function notes() {
  if (patterns[lang]) return patterns[lang];
  const plain = (part) => part.replace(/[.*+?^${}()|[\]\\]/g, "\\$&");
  const rows = data.notes[lang] ?? [];
  const heads = rows.map(([note]) => note).filter((note) => note.endsWith(": ")).map(plain).join("|");
  return patterns[lang] = rows.map(([note, own]) => {
    const text = (heads && note.startsWith("{}") ? `(?!${heads})` : "") + note.split("{}").map(plain).join("((?:(?!; ).)*?)");
    return { own, begins: note.endsWith(": "), is: new RegExp(note.endsWith(": ") ? text : `${text}(?=; |$)`, "iy") };
  });
}

// What the program says beside a result, note by note, in the page's language. A value of a note
// (a gene, a number) stands as stored, and a note without a translation stays in English.
function said(text) {
  if (!text || !data.notes[lang]) return text ?? "";
  let told = "";
  let at = 0;
  while (at < text.length) {
    let found;
    const note = notes().find(({ is }) => {
      is.lastIndex = at;
      return (found = is.exec(text));
    });
    const end = text.indexOf("; ", at);
    const part = found ? found[0] : text.slice(at, end < 0 ? text.length : end);
    let value = 0;
    told += note ? note.own.replace(/\{\}/g, () => said(found[++value])) : listed(part);
    at += part.length;
    if (note?.begins) continue;
    if (at < text.length) told += "; ";
    at += 2;
  }
  return told;
}

// Names in a note, each by `term`: diseases ("A / B and 2 more"), or ClinPGx's annotations with
// their level and medicines ("1449 (level 2A: warfarin, phenprocoumon)"), or a rating ("Disputed for A").
function listed(text) {
  if (term(text) !== text) return term(text);
  const [, some, more] = /^(.*?)(?: and (\d+) more)?$/s.exec(text);
  const [, rating, name] = /^(.+?) for (.+)$/s.exec(some) ?? [];
  if (rating && term(rating) !== rating) return `${term(name)}: ${term(rating)}`;
  const named = some.split(" / ").map(term).join(" / ")
    .replace(/\(level ([^:()]+): ([^()]+)\)/g, (_, level, drugs) => `(${t("note_level", { level, drugs: drugs.split(", ").map(term).join(", ") })})`);
  return more ? `${named}${t("more", { n: more })}` : named;
}

// A source's level: ClinVar's class before its stars, another source's level, or a note.
function graded(text, source = "clinvar") {
  if (typeof text !== "string") return text;
  const [, own, stars = ""] = /^(.*?)( \(\d★\))?$/s.exec(readable(text, source));
  if (term(own) !== own) return term(own) + stars;
  return (source === "clinvar" ? own.split(", ").map(term).join(", ") : said(own)) + stars;
}

// A gene result's phenotype: PharmCAT joins several with `; ` and writes a medicine's as
// `<medicines> response` and an allele's as `*15:02 negative`.
function phenotypeText(phenotype) {
  if (!data.names[lang]) return phenotype;
  return phenotype.split("; ").map((part) => {
    const drugs = /^(.+) response$/.exec(part);
    if (drugs) return t("drug_response", { drugs: drugs[1].split(", ").map(term).join(", ") });
    const allele = /^(\*\S+) (positive|negative)$/.exec(part);
    return allele ? `${allele[1]} ${term(allele[2])}` : term(part);
  }).join("; ");
}

// ClinVar's strings read as words, `_` a space and `|` a comma; the data stays as stored,
// and another source's text (`pgsc_calc`, a transcript id) is its own.
function readable(text, source = "clinvar") {
  return typeof text === "string" && source === "clinvar" ? text.replace(/_/g, " ").replace(/\|/g, ", ") : text;
}

function joined(...parts) {
  return parts.filter((part) => part !== null && part !== undefined && part !== "").join(", ");
}

const firstThree = (names) => names.slice(0, 3).join(", ") + (names.length > 3 ? t("more", { n: names.length - 3 }) : "");

// Whether the closed topic took a name away and left the record none that one copy can cause:
// then nothing is said of what the record does not name.
const namesHeld = (f) => !f.diseases.length && Boolean((f.behind ?? f.opened)?.names.length || f.behind?.claim);

// What a ClinVar record names, for the feed and the Doctor sheet both: what one copy can cause, and
// apart what needs two (`evidence.clinvar.Heading`); empty where it names nothing. It speaks of the
// record alone, never of what the sources know. Names with one translation are one name, so a
// record's count of the rest is the same wherever it stands.
function recordDiseases(f) {
  const name = (one) => term(readable(one));
  const own = [...new Set(f.diseases.map(name))];
  const names = (f.claim.two_copies_condition ?? "").split("|").filter(Boolean).map(name).join(", ");
  if (own.length) return [firstThree(own), names && t("two_copies", { names })].filter(Boolean).join("; ");
  return names && t(namesHeld(f) ? "two_copies" : "two_copies_only", { names });
}

// A ClinVar claim's subtitle: a drug-response row's drugs (its conditions `<drug>_response…`)
// and what grades it (A3s: never its stars); else its classification and the first three of its `diseases` (`genokeeper.labels`).
function clinvarHeadline(f) {
  const { classification, condition } = f.claim;
  const parts = String(condition || "").split("|");
  const drugs = [...new Set(parts.map((part) => /^(.+?)_response(?:_-_|$)/i.exec(part)?.[1]).filter(Boolean)
    .map((drug) => readable(drug).toLowerCase()))];
  if (classification === "drug_response" && drugs.length) {
    return [t("drug_response", { drugs: drugs.map(term).join(", ") }), said(f.validity.reason)].filter(Boolean).join("; ");
  }
  return [graded(classification), recordDiseases(f)].filter(Boolean).join(f.diseases.length ? ", " : "; ");
}

// A slice 3f claim's result (HLA, MITOMAP, HHV-6, ROH, blood groups, ancestry, traits), or
// undefined for any other claim type.
function typingHeadline(claim) {
  switch (claim.type) {
    case "hla_allele":
      return joined(t("hla_allele", claim), term(claim.condition));
    case "hla_association":
      return joined(t("hla_association", claim), term(claim.condition));
    case "hla_coeliac": {
      const t1k = claim.t1k || {};
      const types = [["DQ2.5", t1k.dq25], ["DQ2.2", t1k.dq22], ["DQ8", t1k.dq8]].filter(([, n]) => n).map(([name]) => name);
      const found = types.length ? t("coeliac_found", { types: types.join(", ") }) : t1k.half ? t("coeliac_half") : t("coeliac_none");
      return t("coeliac", { found });
    }
    case "hla_table": {
      return t("hla_table", { n: (claim.genes || []).length });
    }
    case "mitomap":
      return joined(`MITOMAP ${claim.allele}`, claim.condition, typeof claim.level === "number" ? t("mitomap_level", { level: percent(claim.level) }) : null);
    case "hhv6_ici":
      return joined(t("hhv6", { species: claim.species || "HHV-6" }), typeof claim.ratio === "number" ? t("hhv6_ratio", claim) : null);
    case "roh_summary": {
      return t("roh", { n: claim.n_long || 0, mb: ((claim.total_long || 0) / 1e6).toFixed(2) });
    }
    case "blood_group":
      return t("blood_group", { system: claim.system, value: claim.phenotype || claim.genotype || t("unknown_f") });
    case "ancestry_similarity":
      return t("ancestry_similarity", { population: claim.population || t("unknown_f") }) + (claim.low_confidence ? t("low_confidence") : "");
    case "ancestry_admixture": {
      const shares = Object.entries(claim.proportions || {}).sort(([, a], [, b]) => b - a);
      return t("ancestry_admixture", { shares: shares.map(([group, share]) => `${group} ${percent(share)}`).join(", ") || t("unknown_pl") });
    }
    case "ancestry_closest": {
      const near = claim.closest || [];
      // The second reference's answer for its one group follows the line; "not confirmed" is in the reason.
      const check = claim.independent_check || {};
      const second = check.status === "confirmed" ? t("closest_confirmed", { group: check.group }) : "";
      if (claim.no_close_group || !near.length) return t("closest_none");
      if (claim.clearly_closest) return t("closest_clear", { group: near[0].group, n: near[0].n }) + second;
      const listed = near.map((g) => `${g.group} (${g.n})`).join(", ");
      return t(claim.nearer_unnamed_group ? "closest_unnamed" : "closest_near", { groups: listed }) + second;
    }
    case "ancestry_neanderthal":
      return typeof claim.share === "number" ? t("neanderthal", { share: (100 * claim.share).toFixed(2) }) : t("no_neanderthal");
    case "trait": {
      const result = claim.result;
      const shown = M.trait_results[result] ?? (typeof result === "number" ? t("effect_copies", { n: result }) : result ?? t("unknown_m"));
      return `${M.traits[claim.trait] || claim.trait}: ${shown}`;
    }
    default:
      return undefined;
  }
}

// The row's result: each claim type's own, else its gene call's, else its condition.
function headline(f) {
  const claim = f.claim || {};
  const call = f.gene_call;
  const typed = typingHeadline(claim);
  if (typed !== undefined) return typed;
  if (claim.type === "clinvar_germline") return clinvarHeadline(f);
  // ClinPGx's level is the grade (`sources.pharmgkb` writes "ClinPGx level <level>").
  const clinpgx = /^ClinPGx level (\S+)$/.exec(f.validity.source_level || "");
  if (claim.type === "pharmgkb_clinical_annotation" && clinpgx && (claim.drugs || []).length) {
    return t("drug_response_clinpgx", { drugs: claim.drugs.map((d) => term(d.drug)).join(", "), level: clinpgx[1] });
  }
  if (claim.type === "mito_haplogroup") return t("mito_haplogroup", { haplogroup: claim.haplogroup || t("unknown_f") });
  if (claim.type === "y_haplogroup") return t("y_haplogroup", { haplogroup: claim.haplogroup || t("unknown_f") });
  // What a laboratory measures in blood: the line says that this is no measurement, and calls
  // neither end of it good or bad (`LAB_MARK` in `genokeeper.sources.prs`).
  if (claim.type === "pgs" && claim.lab_test) return t("lab_score", { test: term(claim.condition), decile: percentile(f.effect) });
  if (claim.type === "pgs") return `${term(claim.condition)}: ${percentile(f.effect)}${claim.weak ? `, ${t("weak_power")}` : ""}${claim.unfavourable === "low" ? `, ${t("low_unfavourable")}` : ""}`;
  if (claim.type === "apoe_diplotype") return t("apoe", { diplotype: claim.diplotype || t("unknown_m") });
  if (claim.type === "predicted_variant") return joined(claim.classification, claim.consequence, claim.hgvsp || claim.hgvsc);
  if (claim.type === "repeat_expansion" && call) {
    return joined(call.diplotype || t("no_size"), M.repeat_classes[claim.class] || claim.class, call.phenotype);
  }
  if (call) return `${call.diplotype || t("no_diplotype")}, ${call.phenotype ? phenotypeText(call.phenotype) : t("no_phenotype")}`;
  return term(claim.condition) || claim.type;
}

function markerLine(f) {
  const { marker, genotype } = f;
  const parts = [];
  if (marker.grch38 === null) {
    parts.push(t("gene_level"));
  } else {
    parts.push(marker.rsid || `GRCh38 ${marker.grch38}`);
    if (contig(f) === "chrM") {
      // mutserve's dosage 1 is presence in the mitochondria, at the level its warning gives.
      parts.push(t(genotype.dosage === "0" ? "chrM_absent" : "chrM_present", genotype));
      parts.push(...f.reliability.warnings.filter((w) => w.startsWith("heteroplasmy")).map(said));
    } else {
      parts.push(t("copies", genotype));
    }
  }
  parts.push(graded(f.validity.source_level, f.sources[0].source));
  return parts.filter((part) => part).join(" · ");
}

function bar(label, levels, level, kind) {
  const track = el("span", `bar ${kind}`);
  const fill = el("i");
  fill.style.width = `${(100 * (levels.indexOf(level) + 1)) / levels.length}%`;
  track.append(fill);
  return [el("span", "", label), track, el("span", "", M.levels[level][1])];
}

function genotypeText(f) {
  const call = f.gene_call;
  if (call) {
    const callers = Object.entries(call.callers || {}).map(([name, c]) => `${name} ${c}`);
    return [
      t("reliability_is", { level: M.levels[call.level][0] }),
      t("callers", { callers: callers.join("; ") || t("none") }),
      ...call.warnings.map(said),
    ].join(", ");
  }
  const r = f.reliability;
  if (r.level === null) return t("no_genotype");
  let pWrong = t("not_measured");
  if (r.p_wrong !== null) {
    const ci = r.p_wrong_ci ? ` [${r.p_wrong_ci.map((p) => p.toExponential(1)).join(", ")}]` : "";
    // As `genokeeper.align.MEASURED_ON` has it.
    const machine = data.versions.platform === "illumina" ? "Illumina NovaSeq 6000" : "DNBSEQ-T7";
    pWrong = t("p_wrong_measured", { p: r.p_wrong.toExponential(1), ci, machine });
  }
  return [
    f.genotype.gt,
    t("reliability_is", { level: M.levels[r.level][0] }),
    t("p_wrong", { p: pWrong }),
    r.gq === null ? null : `GQ ${r.gq}`,
    r.row_type,
    t("flags", { flags: r.flags.join(", ") || t("none") }),
    ...r.warnings.map(said),
  ].filter((part) => part !== null).join(", ");
}

// How accurate the row really is: the measured chance that the reading is wrong, a score's
// own limit, or that nobody measured it.
function accuracyText(f) {
  const p = f.reliability.p_wrong;
  if (p === null) return t((f.claim || {}).type === "pgs" ? "accuracy_score" : "accuracy_unmeasured");
  const key = p < 0.001 ? "accuracy_under" : p > 0.99 ? "accuracy_over" : "accuracy";
  return t(key, { p: SHARE.format(key === "accuracy" ? p : p < 0.001 ? 0.001 : 0.99) });
}

// How accurate the result is and the ordinary test that answers better: by a score's trait,
// else the one its source names. On the Doctor sheet they end the grey line, `after` its words.
function accuracy(f, after) {
  const test = M.better_tests[f.claim?.trait_efo] ?? term(f.better_test);
  const line = el("div", "note", [after, accuracyText(f)].filter(Boolean).join(" · "));
  if (test) line.append(` · ${t("better_test")}: `, el("span", "", test));
  return line;
}

function effectText(effect) {
  const parts = [];
  const { relative, absolute, score } = effect;
  if (relative) {
    const ci = relative.ci ? ` [${relative.ci.join(", ")}]` : "";
    parts.push(`${relative.measure} ${relative.value}${ci}`);
  }
  if (absolute) {
    parts.push(t("risk", absolute));
  }
  if (score) {
    const z = (score.z === null ? "" : `, z ${score.z}`) + (score.z_norm2 === undefined || score.z_norm2 === null ? "" : `, Z_norm2 ${score.z_norm2}`);
    parts.push(t("score", { ...score, percentile: percentile(effect), z }));
  }
  return parts.join("; ");
}

// A REViewer image is a file on this machine. Its anchor comes from the `file://` literal
// here, which no stored text can move because the CSP pins this script by hash and the
// path only follows the prefix, percent-encoded; a path that is not absolute gets no link.
function imageLink(claim) {
  if (typeof claim.image !== "string" || !claim.image.startsWith("/")) return null;
  const a = el("a", "", t("reads_image"));
  a.href = `file://${encodeURI(claim.image)}`;
  a.target = "_blank";
  a.rel = "noopener noreferrer";
  return labelled(t("reads"), a);
}

// What ClinPGx says of the person's own genotype, how common that is, and its page.
function clinpgxText(claim) {
  if (!("genotype_label" in claim)) return null;
  const p = claim.genotype_share;
  const key = p < 0.01 ? "genotype_share_under" : p > 0.99 ? "genotype_share_over" : "genotype_share";
  const share = typeof p === "number" ? t(key, { share: percent(p) }) : null;
  const who = claim.genotype_label ? `${joined(claim.genotype_label, share)}. ` : "";
  const page = el("a", "", "ClinPGx");
  page.href = CLINPGX + encodeURIComponent(claim.annotation_id);
  page.target = "_blank";
  page.rel = "noopener noreferrer";
  return labelled(t("clinpgx_says"), `${who}${claim.text || t("clinpgx_no_text")} `, page);
}

// The explanation in the page's language, else in the one it was written in.
const explained = ({ explanations = {} }) => explanations[lang] ?? Object.values(explanations)[0];

function opened(f) {
  const box = el("div", "open");
  box.append(el("b", "", t("what_it_means")));
  const e = explained(f);
  if (e) {
    // "claude-opus-5-5" reads "Opus 5.5", "claude-sonnet-4-20250514" "Sonnet 4"; another id stays as stored.
    const id = /^claude-([a-z]+)-(\d+)(?:-(\d{1,2}))?(?:-\d{8})?$/.exec(e.model);
    const model = id ? `${id[1][0].toUpperCase()}${id[1].slice(1)} ${id[2]}${id[3] ? `.${id[3]}` : ""}` : e.model;
    const tip = t("explanation_tooltip", { model, demo: data.demo ? t("for_this_demo") : "" });
    // An engaging entry's gist leads; every generated text carries the tooltip.
    const parts = [...(e.gist ? [el("span", "gist", e.gist)] : []), el("span", "", e.text),
      el("span", "note", t("written_by", { model: e.model, cites: e.cites.join(", ") }))];
    for (const part of parts) {
      part.setAttribute("title", tip);
      part.setAttribute("aria-description", tip);
    }
    box.append(...parts);
  } else {
    box.append(el("span", "", t("no_explanation")));
  }
  box.append(labelled(t("genotype"), genotypeText(f)));
  const v = f.validity;
  const own = v.source_level ? ` (${graded(v.source_level, f.sources[0].source)})` : "";
  box.append(labelled(t("evidence"), `${M.levels[v.level][0]}${own}`, ...(v.reason ? ["; ", said(v.reason)] : [])));
  if (f.claim?.disputed) box.append(labelled(t("disputed_label"), said(f.claim.disputed)));
  const clinpgx = clinpgxText(f.claim || {});
  if (clinpgx) box.append(clinpgx);
  if (f.effect) box.append(labelled(t("effect"), effectText(f.effect)));
  const image = imageLink(f.claim || {});
  if (image) box.append(image);
  box.append(labelled(t("actionable"), t(f.actionable ? "yes" : "no")));
  if (f.dates) box.append(labelled(t("dates"), datesText(f.dates)));
  const sources = el("ul");
  for (const s of f.sources) sources.append(el("li", "", t("source_version", s)));
  box.append(el("b", "", t("sources")), sources);
  return box;
}

function row(f) {
  const details = el("details", "row");
  const summary = el("summary");
  const main = el("div");
  // A result with no gene (a score, a haplogroup, ancestry) reads as its own headline.
  const raw = f.gene ? `${f.gene}: ${headline(f)}` : headline(f);
  const e = explained(f);
  // The model's plain headline leads; the source's own words stay just under it.
  // The model sometimes names the gene in its title already.
  const named = !f.gene || e?.title.toUpperCase().includes(f.gene.toUpperCase());
  if (e) main.append(el("b", "", named ? e.title : `${f.gene}: ${e.title}`), el("div", "note", raw));
  else main.append(el("b", "", raw));
  main.append(el("div", "sub", markerLine(f)));
  if (f.claim?.disputed) main.append(el("div", "warn", t("disputed_label")));
  main.append(accuracy(f), ...heldBack(f));
  if (["chrX", "chrY"].includes(contig(f))) main.append(el("div", "warn", t("haploid_note")));
  const pair = el("div", "pair");
  const level = f.reliability.level || (f.gene_call && f.gene_call.level);
  if (level) pair.append(...bar(t("bar_genotype"), SCALES.reliability, level, "rel"));
  pair.append(...bar(t("bar_evidence"), SCALES.validity, f.validity.level, "ev"));
  summary.append(main, pair);
  details.append(summary, opened(f));
  return details;
}

// A view's findings that hold the typed text. Each item's `search` is
// `genokeeper.query.searchable`'s, and so is the typed text. The rows are searched once per
// typed text, and each view's count kept until the text or the chosen group changes.
let matched = { search: null, group: "", ids: null, counts: new Map() };
const stale = () => matched.search !== state.search || matched.group !== state.group;
function searched(view) {
  if (stale()) {
    const { search, group } = state;
    const q = search.toLowerCase().replaceAll("_", " ").replaceAll("|", ", ");
    const ids = new Set(Object.keys(data.items).filter((id) => (!group || data.items[id].audience === group) && item(id).search.includes(q)));
    matched = { search, group, ids, counts: new Map() };
  }
  return view.findings.filter((id) => shows(id) && matched.ids.has(id));
}

// The number of findings the view `key` (`<reliability>|<validity>|<topic>`) shows.
function count(key) {
  if (stale() || !matched.counts.has(key)) {
    const n = searched(data.views[key]).length;
    matched.counts.set(key, n);
  }
  return matched.counts.get(key);
}

function level(name) {
  return name === null || name === undefined ? "—" : M.levels[name] ? M.levels[name][0] : name;
}

// A date on the oldest snapshot, for a statement already in it, is "on or before" it.
function day(dates, name, before) {
  const date = dates[name];
  if (date === null) return "—";
  return dates.on_or_before && date === data.changes.oldest ? `${before} ${date}` : date;
}

function datesText(dates) {
  return [
    t("found_on", { date: day(dates, "first_found", t("on_or_before")) }),
    t("changed_on", { date: day(dates, "last_changed", t("on_or_before")) }),
    t("assessment_changed_on", { date: day(dates, "assessment_changed", t("on_or_before")) }),
  ].join(", ");
}

// A release that is a date (`20261108`) in ISO form; any other stays as stored.
function iso(release) {
  return /^\d{8}$/.test(release) ? `${release.slice(0, 4)}-${release.slice(4, 6)}-${release.slice(6)}` : release;
}
