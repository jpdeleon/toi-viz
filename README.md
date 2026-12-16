# toi-viz
TOI visualization plots

## Source
* data: [raw](https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv), [table](https://exoplanetarchive.ipac.caltech.edu/cgi-bin/TblView/nph-tblView?app=ExoTbls&config=TOI)
* [code](github.com/jpdeleon/toi-viz)

## Output
* https://jpdeleon.github.io/toi-viz

## Rationale
- TOI list is growing quickly and updated frequently
- There is a need to easily identify the most interesting targets, thru
  - interactive pre-defined plots
  - simple filtering
  - etc

## Framework options
- altair, panel, hvplot
- pyscript
  - pro: no need for webserver; (python) code integrated in html code 
  - con: html file does not render properly in local browser, except in gh-pages
- bokeh
- flask
- ~~streamlit~~ does not output static html


## Rebuild the Pages chart

The explorer reads the Altair chart in `assets/sky.json` and the target catalog
in `assets/targets.json`. To refresh the TOIs, download the public ExoFOP CSV
and rebuild the two assets with Python 3.11 or newer and uv.

```sh
curl -fL https://exofop.ipac.caltech.edu/tess/json/tois.csv -o data/TOIs.csv
uv run scripts/build_explorer.py assets/sky.json assets/sky.json \
  --toi-csv data/TOIs.csv --targets-output assets/targets.json
```

To import a new Perren notebook export, pass its standalone HTML file with
embedded data as the first argument.

Cluster filters use the center distance and the count of published member
stars. The TOI table and map use the same TOI filters, while pagination changes
only the table's visible rows. The TESS targets layer switch controls visibility
on the map, and Fit TOIs focuses the viewport on the matching targets.


The coordinate selector displays the same catalog in equatorial (ICRS),
barycentric mean ecliptic (J2000), or Galactic coordinates. The build uses
Astropy to generate the frame rotations. The browser applies them to the
published ICRS positions. Ecliptic and Galactic longitudes are shown from
−180° to +180°, centered on zero.

## Cluster diagnostics

A search that identifies one cluster reveals the diagnostic panels below the
map. The plots follow the pairings in `wakai.cluster.plot_rdp_pmrv` and
`wakai.cluster.plot_xyz_uvw`. The parallax and radial-velocity panels show a
density estimate with measurement ticks when the data support one, and
histograms for sparse or constant samples.

The published catalog includes the original Gaia parallax measurements. The
Cartesian panels use inverse positive parallax for distance, with the catalog
distance available as a fallback. UVW additionally requires both proper
motions and a measured radial velocity. Each panel reports its own sample size.
