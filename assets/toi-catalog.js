const pageSize = 25;
const count = new Intl.NumberFormat();
const decimal = new Intl.NumberFormat(undefined, {maximumFractionDigits: 4});
const dispositions = {
  PC: "Planet candidate",
  APC: "Ambiguous planetary candidate",
  CP: "Confirmed planet",
  KP: "Known planet",
  FP: "False positive",
  FA: "False alarm",
};

export function dispositionLabel(code) {
  return code ? (dispositions[code] ?? code) : "Unclassified";
}

function matchesIdentifier(row, input) {
  const text = input.trim();
  if (!text) return true;
  const [, prefix, identifier] = text.match(/^(?:(TOI|TIC)[\s-]*)?(\d+(?:\.\d*)?)$/i) ?? [];
  if (!identifier) return false;
  const target = prefix ? prefix.toUpperCase() === "TIC" : /^\d{6,}$/.test(identifier);
  return (target ? row.tic : row.toi.toFixed(2)).startsWith(identifier);
}

function appendCell(row, value, className = "") {
  const cell = row.insertCell();
  cell.textContent = value;
  if (className) cell.className = className;
}

function numberOrDash(value) {
  return Number.isFinite(value) ? decimal.format(value) : "—";
}

export function createToiCatalog(targets, onFilter) {
  const input = document.querySelector("#toi-search");
  const disposition = document.querySelector("#toi-disposition");
  const magnitude = document.querySelector("#max-tess-mag");
  const clear = document.querySelector("#clear-toi-filters");
  const summary = document.querySelector("#toi-result-summary");
  const body = document.querySelector("#toi-rows");
  const pageLabel = document.querySelector("#toi-page");
  const previous = document.querySelector("#toi-previous");
  const next = document.querySelector("#toi-next");
  const source = document.querySelector("#toi-source");
  let matches = targets;
  let page = 0;
  let timer;

  const codes = [...new Set(targets.map(row => row.disposition))].sort((a, b) =>
    dispositionLabel(a).localeCompare(dispositionLabel(b)));
  for (const code of codes) {
    const name = dispositionLabel(code);
    disposition.append(new Option(code && name !== code ? `${code} · ${name}` : name, code));
  }
  const latest = targets.reduce((date, row) => row.modified > date ? row.modified : date, "");
  source.textContent = latest ? `ExoFOP catalog · Latest modification ${latest}` : "ExoFOP catalog";

  function renderPage() {
    const start = page * pageSize;
    const end = Math.min(start + pageSize, matches.length);
    const pageCount = Math.max(1, Math.ceil(matches.length / pageSize));
    const fragment = document.createDocumentFragment();
    for (const target of matches.slice(start, end)) {
      const row = document.createElement("tr");
      const title = document.createElement("th");
      title.scope = "row";
      const link = document.createElement("a");
      link.textContent = target.toi.toFixed(2);
      link.href = target.url;
      link.target = "_blank";
      link.rel = "noopener";
      title.append(link);
      row.append(title);
      appendCell(row, target.tic);
      const dispositionCell = row.insertCell();
      const fullDisposition = document.createElement("span");
      fullDisposition.className = "table-disposition-label";
      fullDisposition.textContent = dispositionLabel(target.disposition);
      const shortDisposition = document.createElement("span");
      shortDisposition.className = "table-disposition-code";
      shortDisposition.setAttribute("aria-hidden", "true");
      shortDisposition.textContent = target.disposition || "—";
      dispositionCell.append(fullDisposition, shortDisposition);
      appendCell(row, numberOrDash(target.tess_mag), "numeric");
      appendCell(row, numberOrDash(target.period), "numeric");
      appendCell(row, target.modified || "—");
      fragment.append(row);
    }
    if (!matches.length) {
      const row = document.createElement("tr");
      const cell = row.insertCell();
      cell.colSpan = 6;
      cell.className = "empty-results";
      cell.textContent = "No TOIs match these filters.";
      fragment.append(row);
    }
    body.replaceChildren(fragment);
    const range = matches.length ? ` · Rows ${count.format(start + 1)}–${count.format(end)}` : "";
    summary.textContent = `${count.format(matches.length)} of ${count.format(targets.length)} TOIs${range}`;
    pageLabel.textContent = `Page ${count.format(page + 1)} of ${count.format(pageCount)}`;
    previous.disabled = page === 0;
    next.disabled = page + 1 >= pageCount;
  }

  function update() {
    window.clearTimeout(timer);
    const maxMagnitude = magnitude.valueAsNumber;
    const code = disposition.value;
    const identifier = input.value;
    matches = targets.filter(row =>
      (code === "all" || row.disposition === code)
      && matchesIdentifier(row, identifier)
      && !magnitude.validity.badInput
      && (!Number.isFinite(maxMagnitude)
        || (Number.isFinite(row.tess_mag) && row.tess_mag <= maxMagnitude)));
    clear.disabled = !identifier && code === "all" && !magnitude.value && !magnitude.validity.badInput;
    page = 0;
    renderPage();
    onFilter(matches);
  }

  for (const field of [input, magnitude]) {
    field.addEventListener("input", () => {
      window.clearTimeout(timer);
      timer = window.setTimeout(update, 120);
    });
  }
  disposition.addEventListener("change", update);
  clear.addEventListener("click", () => {
    input.value = "";
    disposition.value = "all";
    magnitude.value = "";
    update();
    input.focus();
  });
  previous.addEventListener("click", () => {
    if (page === 0) return;
    page--;
    renderPage();
  });
  next.addEventListener("click", () => {
    if ((page + 1) * pageSize >= matches.length) return;
    page++;
    renderPage();
  });

  update();
}
