// --- the Guide: what the words mean and what is left out on purpose ----------------------------

function guidePart(title, entries) {
  const list = el("dl");
  list.append(...Object.values(entries).flatMap(([name, text]) => [el("dt", "", name), el("dd", "", text)]));
  return [el("h2", "", title), list];
}

function renderGuide() {
  document.getElementById("guide-about").textContent = t("guide_about");
  document.getElementById("guide").replaceChildren(...guidePart(t("guide_words"), M.guide_terms), ...guidePart(t("guide_left_out"), M.guide_reasons));
}

TABS.guide = { render: renderGuide, controls: [] };
