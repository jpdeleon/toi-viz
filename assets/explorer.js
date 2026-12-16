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
  const response = await fetch("assets/sky.json");
  if (!response.ok) throw new Error(`Chart request failed (${response.status})`);
  const spec = await response.json();
  const catalog = clusterCatalog(spec.datasets);
  for (const {name} of catalog) suggestions.append(new Option(name, name));

  const {view} = await vegaEmbed("#sky-plot", spec, {
    renderer: "canvas",
    actions: {export: true, source: false, compiled: false, editor: false},
    loader: {target: "_blank"},
  });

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
