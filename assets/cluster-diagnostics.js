const radians = Math.PI / 180;
const auPerYearInKmPerSecond = 149597870.7 / 31557600;
const number = new Intl.NumberFormat();

const plots = [
  {
    title: "Astrometry and radial velocity",
    columns: 2,
    panels: [
      ["Sky position", "ra", "dec", "RA (°)", "Dec (°)"],
      ["Parallax", "parallax", null, "Parallax (mas)"],
      ["Proper motion", "pm_ra", "pm_dec", "PM RA (mas/yr)", "PM Dec (mas/yr)"],
      ["Radial velocity", "rv", null, "Radial velocity (km/s)"],
    ],
  },
  {
    title: "Galactic positions and velocities",
    description: "Sun-centered Galactic Cartesian coordinates. The velocity panels use members with measured radial velocities.",
    columns: 3,
    panels: [
      ["X–Y", "x", "y", "X (pc)", "Y (pc)"],
      ["Y–Z", "y", "z", "Y (pc)", "Z (pc)"],
      ["Z–X", "z", "x", "Z (pc)", "X (pc)"],
      ["U–V", "u", "v", "U (km/s)", "V (km/s)"],
      ["V–W", "v", "w", "V (km/s)", "W (km/s)"],
      ["W–U", "w", "u", "W (km/s)", "U (km/s)"],
    ],
  },
];

export function galacticKinematics(row, rotation) {
  if (!Number.isFinite(row.ra) || !Number.isFinite(row.dec)) return row;
  const distance = row.parallax > 0 ? 1000 / row.parallax : row.distance;
  if (!Number.isFinite(distance) || distance <= 0) return row;

  const alpha = row.ra * radians;
  const delta = row.dec * radians;
  const cosAlpha = Math.cos(alpha);
  const sinAlpha = Math.sin(alpha);
  const cosDelta = Math.cos(delta);
  const sinDelta = Math.sin(delta);
  const direction = [cosAlpha * cosDelta, sinAlpha * cosDelta, sinDelta];
  const rotate = ([x, y, z]) => rotation.map(([a, b, c]) => a * x + b * y + c * z);
  const [x, y, z] = rotate(direction).map(component => component * distance);
  const result = {...row, x, y, z};
  if (![row.pm_ra, row.pm_dec, row.rv].every(Number.isFinite)) return result;

  // Gaia PM RA is μα cos(δ). The east and north unit vectors already span the tangent plane.
  const east = [-sinAlpha, cosAlpha, 0];
  const north = [-cosAlpha * sinDelta, -sinAlpha * sinDelta, cosDelta];
  const scale = distance * auPerYearInKmPerSecond / 1000;
  const velocity = direction.map((component, index) =>
    row.rv * component + scale * (row.pm_ra * east[index] + row.pm_dec * north[index]));
  const [u, v, w] = rotate(velocity);
  return {...result, u, v, w};
}

function chartSpec(rows, panel, palette) {
  const [, x, y, xLabel, yLabel] = panel;
  const style = field => ({expr: `diagnosticPalette.${field}`});
  const quantitative = (field, title) => ({
    field, title, type: "quantitative", scale: {zero: false}, axis: {tickCount: 4},
  });
  const tooltip = (field, title) => ({field, title, type: "quantitative", format: ".3~f"});
  const xAxis = quantitative(x, xLabel);
  const base = {
    $schema: "https://vega.github.io/schema/vega-lite/v6.4.1.json",
    width: "container",
    height: "container",
    autosize: {type: "fit", contains: "padding"},
    padding: {left: 8, top: 10, right: 12, bottom: 8},
    background: style("background"),
    params: [{name: "diagnosticPalette", value: palette}],
    config: {
      axis: {
        domainColor: style("axis"),
        tickColor: style("axis"),
        gridColor: style("grid"),
        labelColor: style("labels"),
        titleColor: style("text"),
      },
      view: {stroke: null},
    },
  };

  if (y) {
    return {
      ...base,
      data: {values: rows.map(row => ({gaia: row.gaia, [x]: row[x], [y]: row[y]}))},
      mark: {type: "circle", color: style(x === "u" || x === "v" || x === "w" ? "center" : "member"),
        opacity: 0.72, size: 37, clip: true},
      encoding: {
        x: xAxis,
        y: quantitative(y, yLabel),
        tooltip: [{field: "gaia", title: "Gaia DR3 ID", type: "nominal"},
          tooltip(x, xLabel), tooltip(y, yLabel)],
      },
    };
  }

  const values = rows.map(row => ({[x]: row[x]}));
  if (rows.length < 3 || !values.some(value => value[x] !== values[0][x])) {
    return {
      ...base,
      data: {values},
      mark: {type: "bar", color: style("member")},
      encoding: {
        x: {...xAxis, bin: {maxbins: 10}},
        y: {aggregate: "count", type: "quantitative", title: "Members", axis: {tickMinStep: 1}},
        tooltip: [{aggregate: "count", type: "quantitative", title: "Members"}],
      },
    };
  }

  return {
    ...base,
    data: {values},
    layer: [
      {
        transform: [{density: x, as: [x, "density"]}],
        mark: {type: "area", color: style("member"), line: true, opacity: 0.45},
        encoding: {
          x: xAxis,
          y: {field: "density", type: "quantitative", title: "Density", axis: {tickCount: 4}},
          tooltip: [tooltip(x, xLabel), tooltip("density", "Estimated density")],
        },
      },
      {
        mark: {type: "tick", color: style("center"), thickness: 1, size: 7, opacity: 0.75},
        encoding: {x: xAxis, y: {value: {expr: "height - 5"}}, tooltip: [tooltip(x, xLabel)]},
      },
    ],
  };
}

export function createClusterDiagnostics(members, rotation, currentPalette) {
  const section = document.querySelector("#cluster-diagnostics");
  const title = document.querySelector("#cluster-diagnostics-title");
  const summary = document.querySelector("#cluster-diagnostics-summary");
  const content = document.querySelector("#cluster-diagnostics-plots");
  const link = document.querySelector("#diagnostics-link");
  const membersByCluster = new Map();
  for (const row of members) {
    if (!membersByCluster.has(row.name)) membersByCluster.set(row.name, []);
    membersByCluster.get(row.name).push(row);
  }

  let active;

  function applyTheme() {
    for (const chart of active?.charts ?? []) {
      chart.view.signal("diagnosticPalette", currentPalette()).runAsync().catch(console.error);
    }
  }

  async function draw(placeholder, rows, panel, state) {
    try {
      const chart = await vegaEmbed(placeholder, chartSpec(rows, panel, currentPalette()), {
        actions: false,
        renderer: "canvas",
      });
      if (active !== state) {
        chart.finalize();
        return;
      }
      state.charts.push(chart);
      await chart.view.signal("diagnosticPalette", currentPalette()).runAsync();
    } catch (error) {
      if (active !== state) return;
      const message = document.createElement("p");
      message.textContent = "This plot could not load.";
      placeholder.replaceChildren(message);
      console.error(error);
    }
  }

  function renderGroup(group, rows, state) {
    const container = document.createElement("section");
    container.className = "diagnostics-group";
    const heading = document.createElement("h3");
    heading.textContent = group.title;
    container.append(heading);
    if (group.description) {
      const description = document.createElement("p");
      description.textContent = group.description;
      container.append(description);
    }

    const grid = document.createElement("div");
    grid.className = "diagnostics-grid";
    grid.style.setProperty("--columns", group.columns);
    for (const panel of group.panels) {
      const [name, x, y] = panel;
      const measured = rows.filter(row => Number.isFinite(row[x]) && (!y || Number.isFinite(row[y])));
      const card = document.createElement("article");
      card.className = "diagnostic-card";
      const titleRow = document.createElement("header");
      titleRow.className = "diagnostic-heading";
      const heading = document.createElement("h4");
      heading.textContent = name;
      const count = document.createElement("span");
      count.textContent = `${number.format(measured.length)} of ${number.format(rows.length)} members`;
      titleRow.append(heading, count);
      const placeholder = document.createElement("div");
      placeholder.className = "diagnostic-plot";
      card.append(titleRow, placeholder);
      grid.append(card);
      if (measured.length) {
        state.pending.push({placeholder, measured, panel});
      } else {
        const message = document.createElement("p");
        message.textContent = "No measurements available.";
        placeholder.append(message);
      }
    }
    container.append(grid);
    return container;
  }

  function show(name) {
    if ((active?.name ?? null) === name) return;
    for (const chart of active?.charts ?? []) chart.finalize();
    content.replaceChildren();
    section.hidden = link.hidden = !name;
    active = name ? {name, charts: [], pending: []} : null;
    if (!active) return;

    title.textContent = `${name} · Cluster diagnostics`;
    const rows = (membersByCluster.get(name) ?? []).map(row => galacticKinematics(row, rotation));
    summary.textContent = rows.length
      ? `${number.format(rows.length)} catalog ${rows.length === 1 ? "member" : "members"}`
      : "No member measurements are available for this cluster.";
    if (!rows.length) return;

    const state = active;
    for (const group of plots) content.append(renderGroup(group, rows, state));
    for (const {placeholder, measured, panel} of state.pending) draw(placeholder, measured, panel, state);
    state.pending.length = 0;
  }

  return {applyTheme, show};
}
