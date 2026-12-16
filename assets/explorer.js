import {createClusterDiagnostics} from "./cluster-diagnostics.js?v=diagnostics";
import {createToiCatalog, dispositionLabel} from "./toi-catalog.js?v=filters";

const controls = document.querySelector("#controls");
const search = document.querySelector("#cluster-search");
const minMembers = document.querySelector("#min-members");
const maxDistance = document.querySelector("#max-cluster-distance");
const filterPanel = document.querySelector("#catalog-filter-panel");
if (matchMedia("(max-width: 650px)").matches) filterPanel.open = false;
document.querySelector("#edit-toi-filters").addEventListener("click", () => {
  filterPanel.open = true;
});
const fitTois = document.querySelector("#fit-tois");
const frameSelect = document.querySelector("#sky-frame");
const suggestions = document.querySelector("#cluster-names");
const clear = document.querySelector("#clear-search");
const membersToggle = document.querySelector("#show-members");
const targetsToggle = document.querySelector("#show-targets");
const status = document.querySelector("#plot-status");
const latitudeDomain = [-90, 90];
const radians = Math.PI / 180;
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

function createTooltip(currentFrame) {
  const tooltip = document.querySelector("#object-tooltip");
  const kind = tooltip.querySelector(".object-kind");
  const name = tooltip.querySelector(".object-name");
  const coordinates = tooltip.querySelector(".object-current-coordinates");
  const equatorial = tooltip.querySelector(".object-equatorial-coordinates");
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
    const frame = currentFrame();
    const [lonLabel, latLabel] = frame.labels;
    coordinates.textContent = `${lonLabel} ${decimal.format(datum.sky_lon)}° · ${latLabel} ${decimal.format(datum.sky_lat)}°`;
    equatorial.hidden = !frame.rotation;
    equatorial.textContent = `ICRS · RA ${decimal.format(datum.ra)}° · Dec ${decimal.format(datum.dec)}°`;

    const numeric = (value, unit) =>
      Number.isFinite(value) ? `${decimal.format(value)}${unit ? ` ${unit}` : ""}` : null;
    const fields = [
      ["TIC ID", datum.tic],
      ["Disposition", isTarget ? dispositionLabel(datum.disposition) : null],
      ["TESS magnitude", numeric(datum.tess_mag)],
      ["Orbital period", numeric(datum.period, "days")],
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
    hide,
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

function projectRows(rows, frame) {
  // Copy the ICRS source before Vega assigns dataflow tuple identifiers.
  const west = frame.longitudeDomain[0];
  return rows.map(row => {
    if (!frame.rotation || !Number.isFinite(row.ra) || !Number.isFinite(row.dec)) {
      return {...row};
    }
    const ra = row.ra * radians;
    const dec = row.dec * radians;
    const x = Math.cos(dec) * Math.cos(ra);
    const y = Math.cos(dec) * Math.sin(ra);
    const z = Math.sin(dec);
    const [u, v, w] = frame.rotation.map(([a, b, c]) => a * x + b * y + c * z);
    const longitude = Math.atan2(v, u) / radians;
    return {
      ...row,
      longitude: (longitude - west + 360) % 360 + west,
      latitude: Math.atan2(w, Math.hypot(u, v)) / radians,
    };
  });
}

function projectDatasets(datasets, frame) {
  return Object.fromEntries(Object.entries(datasets).map(([name, rows]) => [
    name, projectRows(rows, frame),
  ]));
}

function expandBounds(bounds, value) {
  if (!Number.isFinite(value)) return;
  bounds[0] = Math.min(bounds[0], value);
  bounds[1] = Math.max(bounds[1], value);
}

function clusterCatalog({centers, members}) {
  const catalog = new Map();
  for (const row of [...centers, ...members]) {
    if (!catalog.has(row.name)) {
      catalog.set(row.name, {
        name: row.name, key: searchKey(row.name),
        longitude: [Infinity, -Infinity], latitude: [Infinity, -Infinity], members: 0,
      });
    }
    const cluster = catalog.get(row.name);
    const coordinates = {
      longitude: row.longitude ?? row.ra,
      latitude: row.latitude ?? row.dec,
    };
    for (const [axis, value] of Object.entries(coordinates)) {
      expandBounds(cluster[axis], value);
    }
  }
  for (const row of centers) catalog.get(row.name).distance = row.distance;
  for (const row of members) catalog.get(row.name).members++;
  return [...catalog.values()].sort((a, b) =>
    a.name.localeCompare(b.name, undefined, {numeric: true}));
}

function paddedDomain(clusters, axis, full) {
  const lo = Math.min(...clusters.map(cluster => cluster[axis][0]));
  const hi = Math.max(...clusters.map(cluster => cluster[axis][1]));
  if (!Number.isFinite(lo) || !Number.isFinite(hi) || (axis === "longitude" && hi - lo > 180)) {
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

async function loadJson(url) {
  const response = await fetch(url);
  if (!response.ok) throw new Error(`Could not load ${url} (${response.status})`);
  return response.json();
}

async function startExplorer() {
  const [spec, targets] = await Promise.all([
    loadJson("assets/sky.json?v=filters"),
    loadJson("assets/targets.json?v=filters"),
  ]);
  const palette = spec.params.find(parameter => parameter.name === "skyPalette");
  palette.value = currentPalette();
  const sourceDatasets = {...spec.datasets, targets};
  const frames = spec.usermeta.frames;
  const diagnostics = createClusterDiagnostics(
    sourceDatasets.members, frames.galactic.rotation, currentPalette,
  );
  let frame = frames[frameSelect.value];
  spec.datasets = projectDatasets(sourceDatasets, frame);
  spec.params.find(parameter => parameter.name === "skyAxes").value = frame.axes;
  let catalog = clusterCatalog(spec.datasets);
  for (const {name} of catalog) suggestions.append(new Option(name, name));

  const tooltip = createTooltip(() => frame);
  const {view} = await vegaEmbed("#sky-plot", spec, {
    renderer: "canvas",
    tooltip: tooltip.hover,
    actions: {export: true, source: false, compiled: false, editor: false},
    loader: {target: "_blank"},
    patch: vegaSpec => {
      for (const axis of vegaSpec.axes) {
        if (!axis.title) continue;
        const coordinate = axis.scale === "x" ? "longitude" : "latitude";
        axis.title = {signal: `skyAxes.${coordinate}`};
      }
      return vegaSpec;
    },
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
    diagnostics.applyTheme();
    render();
  }

  themeSwitch.addEventListener("click", applyChartTheme);
  applyChartTheme();

  let selected = [];
  let matchingTois = targets;
  let projectedTois = spec.datasets.targets;
  let clusterFiltersActive = false;
  let updateTimer;

  function setDomain(longitude, latitude) {
    view.signal("skyZoom_sky_lon", longitude.slice())
      .signal("skyZoom_sky_lat", latitude.slice());
  }

  function fitSelection() {
    setDomain(
      paddedDomain(selected, "longitude", frame.longitudeDomain),
      paddedDomain(selected, "latitude", latitudeDomain),
    );
  }

  function render() {
    view.runAsync().catch(showError);
  }

  function updateStatus() {
    let clusterMessage;
    if (!clusterFiltersActive) {
      clusterMessage = `All sky · ${count.format(catalog.length)} clusters`;
    } else if (!selected.length) {
      clusterMessage = "No matching clusters";
    } else {
      const stars = selected.reduce((total, cluster) => total + cluster.members, 0);
      const label = selected.length === 1 ? selected[0].name : `${count.format(selected.length)} matching clusters`;
      clusterMessage = `${label} · ${count.format(stars)} ${stars === 1 ? "member" : "members"}`;
    }
    const toiMessage = targetsToggle.checked
      ? `${count.format(matchingTois.length)} TESS targets`
      : "TESS targets hidden";
    status.textContent = `${clusterMessage} · ${toiMessage}`;
    fitTois.disabled = !targetsToggle.checked || !matchingTois.length;
  }

  function updateSearch() {
    window.clearTimeout(updateTimer);
    const text = search.value.trim();
    const query = searchKey(text);
    const minimum = minMembers.valueAsNumber;
    const maximum = maxDistance.valueAsNumber;
    const invalid = !minMembers.validity.valid || !maxDistance.validity.valid;
    clusterFiltersActive = Boolean(text || minMembers.value || maxDistance.value || invalid);
    clear.disabled = !(search.value || clusterFiltersActive);

    const exact = query ? catalog.filter(cluster => cluster.key === query) : [];
    const named = !text ? catalog : exact.length ? exact
      : query ? catalog.filter(cluster => cluster.key.includes(query)) : [];
    selected = clusterFiltersActive && !invalid ? named.filter(cluster =>
      (!Number.isFinite(minimum) || cluster.members >= minimum)
      && (!Number.isFinite(maximum)
        || (Number.isFinite(cluster.distance) && cluster.distance <= maximum))) : [];
    view.signal("selectedClusters", clusterFiltersActive ? selected.map(cluster => cluster.name) : null);
    tooltip.hide();
    updateStatus();
    fitSelection();
    render();
    diagnostics.show(selected.length === 1 ? selected[0].name : null);
  }

  for (const field of [search, minMembers, maxDistance]) {
    field.addEventListener("input", () => {
      window.clearTimeout(updateTimer);
      updateTimer = window.setTimeout(updateSearch, 120);
    });
  }
  clear.addEventListener("click", () => {
    search.value = "";
    minMembers.value = "";
    maxDistance.value = "";
    updateSearch();
    search.focus();
  });
  frameSelect.addEventListener("change", () => {
    const nextFrame = frames[frameSelect.value];
    if (nextFrame === frame) return;
    window.clearTimeout(updateTimer);
    tooltip.hide();
    frame = nextFrame;
    const datasets = projectDatasets({...sourceDatasets, targets: matchingTois}, frame);
    catalog = clusterCatalog(datasets);
    projectedTois = datasets.targets;
    for (const [name, rows] of Object.entries(datasets)) view.data(name, rows);
    view.signal("skyAxes", frame.axes);
    updateSearch();
  });
  membersToggle.addEventListener("change", () => {
    view.signal("showMembers", membersToggle.checked);
    render();
  });
  targetsToggle.addEventListener("change", () => {
    view.signal("showTargets", targetsToggle.checked);
    tooltip.hide();
    updateStatus();
    render();
  });
  document.querySelector("#reset-view").addEventListener("click", () => {
    fitSelection();
    render();
  });
  for (const [id, factor] of [["zoom-in", 0.65], ["zoom-out", 1 / 0.65]]) {
    document.querySelector(`#${id}`).addEventListener("click", () => {
      setDomain(
        zoomDomain(view.scale("x").domain(), factor, frame.longitudeDomain),
        zoomDomain(view.scale("y").domain(), factor, latitudeDomain),
      );
      render();
    });
  }

  fitTois.addEventListener("click", () => {
    const bounds = {longitude: [Infinity, -Infinity], latitude: [Infinity, -Infinity]};
    for (const row of projectedTois) {
      expandBounds(bounds.longitude, row.longitude ?? row.ra);
      expandBounds(bounds.latitude, row.latitude ?? row.dec);
    }
    setDomain(
      paddedDomain([bounds], "longitude", frame.longitudeDomain),
      paddedDomain([bounds], "latitude", latitudeDomain),
    );
    tooltip.hide();
    render();
  });

  createToiCatalog(targets, matches => {
    matchingTois = matches;
    projectedTois = projectRows(matches, frame);
    view.data("targets", projectedTois);
    tooltip.hide();
    updateStatus();
    render();
  });
  updateSearch();
  controls.disabled = false;
}

function showError(error) {
  controls.disabled = true;
  status.textContent = "The sky plot could not load. Refresh the page to try again.";
  console.error(error);
}

startExplorer().catch(showError);
