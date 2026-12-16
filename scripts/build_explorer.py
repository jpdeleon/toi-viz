# /// script
# requires-python = ">=3.11"
# dependencies = ["altair==6.4.0", "astropy==7.2.0"]
# ///
"""Build the Pages chart from a Perren HTML export or the published chart JSON."""

import argparse
import json
import re
from pathlib import Path
from urllib.parse import quote

import altair as alt
import numpy as np
from astropy.coordinates import BarycentricMeanEcliptic, CartesianRepresentation, Galactic, ICRS
from astropy.time import Time


def read_datasets(source):
    text = source.read_text(encoding="utf-8")
    if source.suffix == ".json":
        return json.loads(text)["datasets"]

    spec_match = re.search(r"\b(?:var|const|let) spec\s*=\s*", text)
    if not spec_match:
        raise ValueError("Expected a Perren Altair HTML export with embedded data")
    spec, _ = json.JSONDecoder().raw_decode(text, spec_match.end())
    members, targets, centers = (
        spec["datasets"][layer["data"]["name"]] for layer in spec["layer"]
    )
    return {
        "members": [
            {
                "name": row["Name"],
                "ra": row["RA_ICRS"],
                "dec": row["DE_ICRS"],
                "gaia": str(row["GaiaDR3"]),
                "distance": row["distance"],
                "parallax": row["Plx"],
                "pm_ra": row["pmRA"],
                "pm_dec": row["pmDE"],
                "rv": row["RV"],
                "magnitude": row["Gmag"],
            }
            for row in members
        ],
        "targets": [
            {
                "ra": row["RA"],
                "dec": row["Dec"],
                "toi": row["TOI"],
                "tic": str(row["TIC ID"]),
                "distance": row["Stellar Distance (pc)"],
                "pm_ra": row["PM RA (mas/yr)"],
                "pm_dec": row["PM Dec (mas/yr)"],
                "comments": row["Comments"],
                "url": "https://exofop.ipac.caltech.edu/tess/target.php?id="
                + quote(str(row["TIC ID"])),
            }
            for row in targets
        ],
        "centers": [
            {
                "name": row["Name"],
                "ra": row["RA_ICRS"],
                "dec": row["DE_ICRS"],
                "distance": row["distance"],
                "pm_ra": row["pmRA"],
                "pm_dec": row["pmDE"],
                "rv": row["Rv_m"],
                "n_50": row["N_50"],
                "url": "https://ucc.ar/_clusters/" + quote(row["Name"], safe=""),
            }
            for row in centers
        ],
    }


def coordinate_frames():
    # Each transformed Cartesian basis vector is a column of the rotation matrix.
    basis = ICRS(CartesianRepresentation(np.eye(3)))
    return {
        "equatorial": {
            "axes": {"longitude": "Right ascension (°)", "latitude": "Declination (°)"},
            "labels": ["RA", "Dec"],
            "longitudeDomain": [0, 360],
        },
        "ecliptic": {
            "axes": {"longitude": "Ecliptic longitude (°)", "latitude": "Ecliptic latitude (°)"},
            "labels": ["λ", "β"],
            "longitudeDomain": [-180, 180],
            "rotation": basis.transform_to(BarycentricMeanEcliptic(equinox=Time("J2000")))
            .cartesian.xyz.value.tolist(),
        },
        "galactic": {
            "axes": {"longitude": "Galactic longitude (°)", "latitude": "Galactic latitude (°)"},
            "labels": ["ℓ", "b"],
            "longitudeDomain": [-180, 180],
            "rotation": basis.transform_to(Galactic()).cartesian.xyz.value.tolist(),
        },
    }


def sky_layer(name):
    return alt.Chart(alt.NamedData(name=name)).transform_calculate(
        sky_lon="isValid(datum.longitude) ? datum.longitude : datum.ra",
        sky_lat="isValid(datum.latitude) ? datum.latitude : datum.dec",
    )


def build_chart(datasets):
    frames = coordinate_frames()
    axes = alt.param(name="skyAxes", value=frames["equatorial"]["axes"])
    selected = alt.param(name="selectedClusters", value=None)
    show_members = alt.param(name="showMembers", value=True)
    show_targets = alt.param(name="showTargets", value=True)
    palette = alt.param(
        name="skyPalette",
        value={
            "background": "#13213C",
            "text": "#E7EFFC",
            "labels": "#BCCBE4",
            "axis": "#4D6287",
            "grid": "#293C5D",
            "center": "#80E0D0",
            "member": "#79A7F4",
            "target": "#F8BC79",
        },
    )
    sky_zoom = alt.selection_interval(
        name="skyZoom", encodings=["x", "y"], bind="scales"
    )
    cluster_filter = "selectedClusters === null || indexof(selectedClusters, datum.name) >= 0"

    x = alt.X(
        "sky_lon:Q",
        scale=alt.Scale(domain=frames["equatorial"]["longitudeDomain"], nice=False),
        axis=alt.Axis(
            title=frames["equatorial"]["axes"]["longitude"],
            tickCount=alt.ExprRef(expr="max(3, floor(width / 85))"),
        ),
    )
    y = alt.Y(
        "sky_lat:Q",
        scale=alt.Scale(domain=[-90, 90], nice=False),
        axis=alt.Axis(
            title=frames["equatorial"]["axes"]["latitude"],
            tickCount=alt.ExprRef(expr="max(3, floor(height / 55))"),
        ),
    )
    motion = [
        alt.Tooltip("distance:Q", title="Distance (pc)", format=".1f"),
        alt.Tooltip("pm_ra:Q", title="PM RA (mas/yr)", format=".2f"),
        alt.Tooltip("pm_dec:Q", title="PM Dec (mas/yr)", format=".2f"),
    ]
    name = alt.Tooltip("name:N", title="Cluster")
    rv = alt.Tooltip("rv:Q", title="Radial velocity (km/s)", format=".1f")

    members = (
        sky_layer("members")
        .transform_filter(f"showMembers && ({cluster_filter})")
        .mark_circle(
            color=alt.ExprRef(expr="skyPalette.member"), opacity=0.55, size=14, clip=True
        )
        .encode(
            tooltip=[
                name,
                alt.Tooltip("gaia:N", title="Gaia DR3"),
                *motion,
                rv,
                alt.Tooltip("magnitude:Q", title="Gaia G mag", format=".2f"),
            ]
        )
        .add_params(sky_zoom)
    )
    targets = (
        sky_layer("targets")
        .transform_filter("showTargets")
        .mark_circle(
            color=alt.ExprRef(expr="skyPalette.target"), size=18, clip=True, cursor="pointer"
        )
        .encode(
            href="url:N",
            opacity=alt.condition(
                "selectedClusters === null", alt.value(0.50), alt.value(0.75)
            ),
            tooltip=[
                alt.Tooltip("toi:Q", title="TOI", format=".2f"),
                alt.Tooltip("tic:N", title="TIC ID"),
                *motion,
                alt.Tooltip("comments:N", title="Comments"),
            ],
        )
    )
    centers = (
        sky_layer("centers")
        .transform_filter(cluster_filter)
        .mark_point(
            shape="diamond",
            color=alt.ExprRef(expr="skyPalette.center"),
            filled=True,
            stroke=alt.ExprRef(expr="skyPalette.background"),
            strokeWidth=0.8,
            opacity=1,
            size=66,
            clip=True,
            cursor="pointer",
        )
        .encode(
            href="url:N",
            tooltip=[name, *motion, rv, alt.Tooltip("n_50:Q", title="N₅₀")],
        )
    )

    return (
        alt.layer(members, targets, centers, datasets=datasets)
        .encode(x=x, y=y)
        .add_params(selected, show_members, show_targets, palette, axes)
        .properties(
            width="container",
            height="container",
            autosize=alt.AutoSizeParams(type="fit", contains="padding"),
            padding={"left": 7, "top": 12, "right": 15, "bottom": 5},
            background=alt.ExprRef(expr="skyPalette.background"),
            usermeta={"frames": frames},
        )
        .configure(font="system-ui")
        .configure_axis(
            labelColor=alt.ExprRef(expr="skyPalette.labels"),
            titleColor=alt.ExprRef(expr="skyPalette.text"),
            domainColor=alt.ExprRef(expr="skyPalette.axis"),
            tickColor=alt.ExprRef(expr="skyPalette.axis"),
            gridColor=alt.ExprRef(expr="skyPalette.grid"),
            labelPadding=6,
            titlePadding=9,
            titleFontSize=12,
        )
        .configure_view(stroke=None)
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    spec = build_chart(read_datasets(args.source)).to_dict()
    args.output.write_text(
        json.dumps(spec, ensure_ascii=False, allow_nan=False, separators=(",", ":")) + "\n",
        encoding="utf-8",
    )
