"use strict";

const controls = document.querySelector("#controls");
const search = document.querySelector("#cluster-search");
const suggestions = document.querySelector("#cluster-names");
const clear = document.querySelector("#clear-search");
const membersToggle = document.querySelector("#show-members");
const targetsToggle = document.querySelector("#show-targets");
const status = document.querySelector("#plot-status");
const fullRA = [0, 360];
const fullDec = [-90, 90];
const count = new Intl.NumberFormat();

const themeSwitch = document.querySelector("#theme-switch");
const root = document.documentElement;

function currentPalette() {
  const style = getComputedStyle(root);
  return Object.fromEntries(Object.entries({
    background: "--panel",
    text: "--text",
    labels: "--secondary",
    axis: "--axis",
    grid: "--grid",
    center: "--center",
    member: "--member",
    target: "--target",
  }).map(([key, property]) => [key, style.getPropertyValue(property).trim()]));
}

function syncThemeSwitch() {
  themeSwitch.setAttribute("aria-checked", String(root.dataset.theme === "dark"));
}

syncThemeSwitch();
themeSwitch.addEventListener("click", () => {
  root.dataset.theme = root.dataset.theme === "dark" ? "light" : "dark";
  syncThemeSwitch();
  try {
    localStorage.setItem("toi-viz-theme", root.dataset.theme);
  } catch {
    // The selected theme still applies for this page.
  }
});

function createTooltip() {
  const tooltip = document.querySelector("#object-tooltip");
  const kind = tooltip.querySelector(".object-kind");
  const name = tooltip.querySelector(".object-name");
  const coordinates = tooltip.querySelector(".object-coordinates");
  const measurements = tooltip.querySelector(".object-measurements");
  const notes = tooltip.querySelector(".object-notes");
  const close = tooltip.querySelector(".object-close");
  const link = tooltip.querySelector(".object-link");
  const decimal = new Intl.NumberFormat(undefined, {maximumFractionDigits: 2});
  let activeDatum;
  let hideTimer;
  let pinned = false;

  function hide() {
    window.clearTimeout(hideTimer);
    tooltip.hidden = true;
    activeDatum = undefined;
    pinned = false;
  }

  function scheduleHide() {
    if (pinned) return;
    window.clearTimeout(hideTimer);
    hideTimer = window.setTimeout(hide, 180);
  }

  function renderDatum(datum) {
    const isTarget = datum.toi != null;
    const isMember = datum.gaia != null;
    tooltip.dataset.kind = isTarget ? "target" : isMember ? "member" : "center";
    kind.textContent = isTarget ? "TESS target" : isMember ? "Cluster member" : "Cluster center";
    name.textContent = isTarget ? `TOI ${Number(datum.toi).toFixed(2)}` : datum.name;
    coordinates.textContent = `RA ${decimal.format(datum.ra)}° · Dec ${decimal.format(datum.dec)}°`;

    const numeric = (value, unit) =>
      Number.isFinite(value) ? `${decimal.format(value)}${unit ? ` ${unit}` : ""}` : null;
    const fields = [
      ["TIC ID", datum.tic],
      ["Gaia DR3 ID", datum.gaia],
      ["Distance", numeric(datum.distance, "pc")],
      ["Proper motion RA", numeric(datum.pm_ra, "mas/yr")],
      ["Proper motion Dec", numeric(datum.pm_dec, "mas/yr")],
      ["Radial velocity", numeric(datum.rv, "km/s")],
      ["Gaia G magnitude", numeric(datum.magnitude)],
      ["N₅₀", numeric(datum.n_50)],
    ];
    measurements.replaceChildren();
    for (const [label, value] of fields) {
      if (value == null || value === "") continue;
      const row = document.createElement("div");
      const term = document.createElement("dt");
      const detail = document.createElement("dd");
      term.textContent = label;
      detail.textContent = value;
      row.append(term, detail);
      measurements.append(row);
    }

    const comment = typeof datum.comments === "string" ? datum.comments.trim() : "";
    notes.textContent = comment;
    notes.hidden = !comment;
    tooltip.scrollTop = 0;
  }

  close.addEventListener("click", hide);
  document.addEventListener("pointerdown", event => {
    if (pinned && !tooltip.contains(event.target)) hide();
  });
  tooltip.addEventListener("pointerenter", () => window.clearTimeout(hideTimer));
  tooltip.addEventListener("pointerleave", scheduleHide);
  document.querySelector("#sky-plot").addEventListener("pointerleave", scheduleHide);
  document.addEventListener("keydown", event => {
    if (event.key === "Escape") hide();
  });
  window.addEventListener("scroll", hide, {passive: true});
  window.addEventListener("resize", hide);

  function show(event, datum, isTap = false) {
    window.clearTimeout(hideTimer);
    if (datum === activeDatum && pinned === isTap) return;
    const pointer = event.changedTouches?.[0] ?? event;
    if (!Number.isFinite(pointer.clientX) || !Number.isFinite(pointer.clientY)) return;
    pinned = isTap;
    tooltip.dataset.pinned = String(pinned);
    tooltip.setAttribute("role", pinned ? "region" : "tooltip");
    if (pinned) tooltip.setAttribute("aria-labelledby", "object-name");
    else tooltip.removeAttribute("aria-labelledby");
    close.hidden = !pinned;
    link.hidden = !(pinned && datum.url);
    if (!link.hidden) link.href = datum.url;

    activeDatum = datum;
    renderDatum(datum);
    tooltip.hidden = false;

    const {offsetWidth: width, offsetHeight: height} = tooltip;
    const edge = 8;
    const gap = 12;
    const right = root.clientWidth - edge;
    const bottom = window.innerHeight - edge;
    const x = pointer.clientX + gap + width <= right
      ? pointer.clientX + gap : pointer.clientX - gap - width;
    const y = pointer.clientY + gap + height <= bottom
      ? pointer.clientY + gap : pointer.clientY - gap - height;
    tooltip.style.left = `${Math.max(edge, Math.min(x, right - width))}px`;
    tooltip.style.top = `${Math.max(edge, Math.min(y, bottom - height))}px`;
  }

  return {
    hover(_handler, event, item, value) {
      if (pinned) return;
      if (value == null || !item?.datum || event.buttons) {
        scheduleHide();
        return;
      }
      show(event, item.datum);
    },
    tap(event, item) {
      if (!item?.tooltip) return;
      event.preventDefault();
      show(event, item.datum, true);
    },
  };
}

function searchKey(text) {
  return text.toLowerCase().replace(/[^\p{L}\p{N}]/gu, "");
}

function clusterCatalog({centers, members}) {
  const catalog = new Map();
  for (const row of [...centers, ...members]) {
    if (!catalog.has(row.name)) {
      catalog.set(row.name, {
        name: row.name, key: searchKey(row.name),
        ra: [Infinity, -Infinity], dec: [Infinity, -Infinity], members: 0,
      });
    }
    const cluster = catalog.get(row.name);
    for (const axis of ["ra", "dec"]) {
      if (Number.isFinite(row[axis])) {
        cluster[axis][0] = Math.min(cluster[axis][0], row[axis]);
        cluster[axis][1] = Math.max(cluster[axis][1], row[axis]);
      }
    }
  }
  for (const row of members) catalog.get(row.name).members++;
  return [...catalog.values()].sort((a, b) =>
    a.name.localeCompare(b.name, undefined, {numeric: true}));
}

function paddedDomain(clusters, axis, full) {
  const lo = Math.min(...clusters.map(cluster => cluster[axis][0]));
  const hi = Math.max(...clusters.map(cluster => cluster[axis][1]));
  if (!Number.isFinite(lo) || !Number.isFinite(hi) || (axis === "ra" && hi - lo > 180)) {
    return full;
  }
  const pad = Math.max(1.5, (hi - lo) * 0.18);
  return [Math.max(full[0], lo - pad), Math.min(full[1], hi + pad)];
}

function zoomDomain(domain, factor, full) {
  const span = Math.min(full[1] - full[0], Math.max(0.05, (domain[1] - domain[0]) * factor));
  const start = Math.max(full[0], Math.min(full[1] - span, (domain[0] + domain[1] - span) / 2));
  return [start, start + span];
}

async function startExplorer() {
  const response = await fetch("assets/sky.json?v=details");
  if (!response.ok) throw new Error(`Chart request failed (${response.status})`);
  const spec = await response.json();
  const palette = spec.params.find(parameter => parameter.name === "skyPalette");
  palette.value = currentPalette();
  const catalog = clusterCatalog(spec.datasets);
  for (const {name} of catalog) suggestions.append(new Option(name, name));

  const tooltip = createTooltip();
  const {view} = await vegaEmbed("#sky-plot", spec, {
    renderer: "canvas",
    tooltip: tooltip.hover,
    actions: {export: true, source: false, compiled: false, editor: false},
    loader: {target: "_blank"},
  });

  let touchStart;
  view.addEventListener("touchstart", event => {
    touchStart = event.touches.length === 1 ? event.changedTouches[0] : undefined;
  });
  view.addEventListener("touchmove", event => {
    if (!touchStart) return;
    const touch = event.changedTouches[0];
    const distance = Math.hypot(touch.clientX - touchStart.clientX, touch.clientY - touchStart.clientY);
    if (distance > 10) touchStart = undefined;
  });
  view.addEventListener("touchend", (event, item) => {
    if (touchStart) tooltip.tap(event, item);
    touchStart = undefined;
  });

  function applyChartTheme() {
    view.signal("skyPalette", currentPalette());
    render();
  }

  themeSwitch.addEventListener("click", applyChartTheme);
  applyChartTheme();

  let selected = [];
  let updateTimer;

  function setDomain(ra, dec) {
    view.signal("skyZoom_ra", ra.slice()).signal("skyZoom_dec", dec.slice());
  }

  function fitSelection() {
    setDomain(paddedDomain(selected, "ra", fullRA), paddedDomain(selected, "dec", fullDec));
  }

  function render() {
    view.runAsync().catch(showError);
  }

  function updateSearch() {
    const text = search.value.trim();
    const query = searchKey(text);
    const exact = catalog.filter(cluster => cluster.key === query);
    const partial = query ? catalog.filter(cluster => cluster.key.includes(query)) : [];
    selected = exact.length ? exact : partial;
    view.signal("selectedClusters", text ? selected.map(cluster => cluster.name) : null);
    clear.disabled = !search.value;

    if (!text) {
      status.textContent = `All sky · ${count.format(catalog.length)} clusters · ${count.format(spec.datasets.targets.length)} TESS targets`;
    } else if (!selected.length) {
      status.textContent = "No matching clusters. Try a different name.";
    } else {
      const stars = selected.reduce((total, cluster) => total + cluster.members, 0);
      const label = selected.length === 1 ? selected[0].name : `${count.format(selected.length)} matching clusters`;
      status.textContent = `${label} · ${count.format(stars)} ${stars === 1 ? "member" : "members"}`;
    }

    fitSelection();
    render();
  }

  search.addEventListener("input", () => {
    window.clearTimeout(updateTimer);
    updateTimer = window.setTimeout(updateSearch, 120);
  });
  clear.addEventListener("click", () => {
    window.clearTimeout(updateTimer);
    search.value = "";
    updateSearch();
    search.focus();
  });
  membersToggle.addEventListener("change", () => {
    view.signal("showMembers", membersToggle.checked);
    render();
  });
  targetsToggle.addEventListener("change", () => {
    view.signal("showTargets", targetsToggle.checked);
    render();
  });
  document.querySelector("#reset-view").addEventListener("click", () => {
    fitSelection();
    render();
  });
  for (const [id, factor] of [["zoom-in", 0.65], ["zoom-out", 1 / 0.65]]) {
    document.querySelector(`#${id}`).addEventListener("click", () => {
      setDomain(
        zoomDomain(view.scale("x").domain(), factor, fullRA),
        zoomDomain(view.scale("y").domain(), factor, fullDec),
      );
      render();
    });
  }

  updateSearch();
  controls.disabled = false;
}

function showError(error) {
  controls.disabled = true;
  status.textContent = "The sky plot could not load. Refresh the page to try again.";
  console.error(error);
}

startExplorer().catch(showError);
