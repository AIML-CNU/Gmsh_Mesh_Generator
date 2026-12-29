"""Evaluate saved Nastran surface meshes with Gmsh and NumPy.

The NAS coordinates produced by tessellate_step.py are in meters.
Example: python evaluate_nas.py coarse.nas fine.nas --report mesh_report.html
"""

import argparse
import csv
from html import escape
import json
from pathlib import Path

import gmsh
import numpy as np


# Shape thresholds for reporting only. NAS files are never changed.
MAX_ASPECT_RATIO = 3.0
MIN_ANGLE_DEG = 20.0
GEOMETRY_COLUMNS = (
    "nodes", "triangles", "rwg_edges", "boundary_edges", "nonmanifold_edges",
    "winding_mismatches", "components", "duplicate_triangles", "degenerate_triangles",
    "area_m2", "size_x_m", "size_y_m", "size_z_m", "aspect_violations", "angle_violations",
)
#   2026.11.20. .nas quality evaluation criterion: METRICS X PERCENTILES
#   P00: MIN value, P100: MAX value, P05: 하위 5% 지점, P50: median, P95: 상위 5% 지점
METRICS = ("edge_m", "area_m2", "aspect_ratio", "min_angle_deg",
            "max_angle_deg", "gamma", "minSICN", "minSIGE")
PERCENTILES = (0, 5, 50, 95, 100)
#   리포트 이유
'''
edge_m_p50	에지 길이의 중앙값으로 메시가 전반적으로 얼마나 촘촘한지 비교할 수 있습니다.
aspect_ratio_p95	큰 값이 불리하므로 P95를 보면 길쭉한 삼각형이 어느 정도인지 비교할 수 있습니다.
min_angle_deg_p05	작은 값이 불리하므로 P05를 보면 각이 특히 작은 삼각형이 어느 정도인지 비교할 수 있습니다.
gamma_p05	내접원과 외접원 반지름의 비로 계산한 형상 품질에서 하위 5% 지점을 보여줍니다.
minSICN_p05	Gmsh의 역조건수 기반 품질 지표에서 하위 5% 지점을 보여줍니다.
minSIGE_p05	Gmsh의 요소 형상 왜곡 지표에서 하위 5% 지점을 보여줍니다.
aspect_violations	Aspect ratio 상한을 실제로 넘긴 삼각형이 몇 개인지 보여줍니다.
angle_violations	최소각 하한을 실제로 밑돈 삼각형이 몇 개인지 보여줍니다.
'''
ELEMENT_COLUMNS = ("file", "element_id", *METRICS, "degenerate", "shape_warning")
SUMMARY_COLUMNS = (
    "file", "status", *GEOMETRY_COLUMNS,
    *(f"{metric}_p{percentile:02}" for metric in METRICS for percentile in PERCENTILES),
    "message", "settings",
)


def _component_count(node_count, edges):
    """Count connected components of the triangle edge graph."""
    parent = list(range(node_count))

    def root(index):
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    components = node_count
    for first, second in edges.tolist():
        first_root, second_root = root(first), root(second)
        if first_root != second_root:
            parent[second_root] = first_root
            components -= 1
    return components


def evaluate_nas(nas_path):
    """Return mesh-level data, NAS element IDs, and per-element data columns."""
    path = Path(nas_path).resolve()
    if path.suffix.lower() != ".nas" or not path.is_file():
        raise ValueError(f"Select an existing .nas file: {path}")
    if gmsh.isInitialized():
        raise RuntimeError("evaluate_nas requires its own Gmsh session.")

    # ------------------------------------------------------------
    # Read the saved nodes, connectivity, and native Gmsh metrics.
    # ------------------------------------------------------------
    gmsh.initialize(readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.open(str(path))
        node_tags, coordinates, _ = gmsh.model.mesh.getNodes()
        element_types, ids, connectivity = gmsh.model.mesh.getElements(2)
        if set(element_types) != {2} or not len(ids[0]):
            raise ValueError("Expected a nonempty mesh containing first-order surface triangles.")
        order = np.argsort(node_tags)
        sorted_tags = node_tags[order]
        if not np.isin(connectivity[0], sorted_tags).all():
            raise ValueError("A triangle references a node absent from the mesh.")
        used_nodes, inverse = np.unique(np.searchsorted(sorted_tags, connectivity[0]), return_inverse=True)
        points = coordinates.reshape(-1, 3)[order[used_nodes]]
        triangles = inverse.reshape(-1, 3)
        element_ids = ids[0]
        gmsh_metrics = {
            metric: gmsh.model.mesh.getElementQualities(element_ids, metric)
            for metric in ("gamma", "minSICN", "minSIGE")
        }
    finally:
        gmsh.finalize()

    if not np.isfinite(points).all():
        raise ValueError("Mesh contains non-finite node coordinates.")

    # ------------------------------------------------------------
    # Measure triangle shape and topology from the saved coordinates.
    # ------------------------------------------------------------
    xyz = points[triangles]
    sides = np.roll(xyz, -1, axis=1) - xyz
    lengths = np.linalg.norm(sides, axis=2)
    twice_area = np.linalg.norm(np.cross(sides[:, 0], -sides[:, 2]), axis=1)
    maximum_length = lengths.max(axis=1)
    degenerate = twice_area <= np.finfo(float).eps * maximum_length**2
    area = twice_area / 2

    previous_sides = np.roll(sides, 1, axis=1)
    angle_dot = -np.sum(previous_sides * sides, axis=2)
    angles = np.degrees(np.arctan2(twice_area[:, None], angle_dot))
    angles[degenerate] = np.nan
    aspect = np.full(len(area), np.nan)
    np.divide(maximum_length * lengths.sum(axis=1), 4 * np.sqrt(3) * area,
              out=aspect, where=~degenerate)
    min_angles = angles.min(axis=1)
    max_angles = angles.max(axis=1)
    aspect_bad = aspect > MAX_ASPECT_RATIO
    angle_bad = min_angles < MIN_ANGLE_DEG

    directed_edges = np.stack((triangles, np.roll(triangles, -1, axis=1)), axis=2).reshape(-1, 2)
    edges, edge_groups, incidence = np.unique(
        np.sort(directed_edges, axis=1), axis=0, return_inverse=True, return_counts=True,
    )
    directions = np.sign(directed_edges[:, 1] - directed_edges[:, 0])
    winding = np.bincount(edge_groups, weights=directions)
    duplicates = len(triangles) - len(np.unique(np.sort(triangles, axis=1), axis=0))
    extent = np.ptp(points, axis=0)
    unique_edge_lengths = np.linalg.norm(points[edges[:, 0]] - points[edges[:, 1]], axis=1)

    per_element = {
        "edge_m": lengths.max(axis=1),
        "area_m2": area,
        "aspect_ratio": aspect,
        "min_angle_deg": min_angles,
        "max_angle_deg": max_angles,
        **gmsh_metrics,
        "degenerate": degenerate,
        "shape_warning": aspect_bad | angle_bad,
    }
    summary = {
        "file": str(path), "nodes": len(points), "triangles": len(triangles),
        "rwg_edges": int(np.count_nonzero(incidence == 2)),
        "boundary_edges": int(np.count_nonzero(incidence == 1)),
        "nonmanifold_edges": int(np.count_nonzero(incidence > 2)),
        "winding_mismatches": int(np.count_nonzero((incidence == 2) & (np.abs(winding) == 2))),
        "components": _component_count(len(points), edges),
        "duplicate_triangles": duplicates, "degenerate_triangles": int(np.count_nonzero(degenerate)),
        "area_m2": float(area.sum()), "size_x_m": extent[0], "size_y_m": extent[1], "size_z_m": extent[2],
        "aspect_violations": int(np.count_nonzero(aspect_bad)), "angle_violations": int(np.count_nonzero(angle_bad)),
    }
    topology_issues = any(summary[key] for key in (
        "nonmanifold_edges", "winding_mismatches", "duplicate_triangles", "degenerate_triangles",
    ))
    summary["status"] = (
        "Topology warning" if topology_issues else "Shape warning" if (aspect_bad | angle_bad).any() else "OK"
    )
    for metric in METRICS:
        values = unique_edge_lengths if metric == "edge_m" else per_element[metric]
        finite_values = values[np.isfinite(values)]
        quantiles = np.percentile(finite_values, PERCENTILES) if finite_values.size else [None] * len(PERCENTILES)
        summary.update((f"{metric}_p{p:02}", value) for p, value in zip(PERCENTILES, quantiles))
    return summary, element_ids, per_element


def _cell(value):
    if value is None:
        return ""
    if isinstance(value, (float, np.floating)):
        return f"{value:.7g}" if np.isfinite(value) else ""
    if isinstance(value, (bool, np.bool_)):
        return int(value)
    return value


def _write_html(report, rows, csv_path, elements_path):
    columns = {
        "file": "NAS", "status": "Status", "triangles": "Triangles", "nodes": "Nodes",
        "rwg_edges": "RWG edges", "boundary_edges": "Boundary edges", "nonmanifold_edges": "Nonmanifold",
        "winding_mismatches": "Winding mismatches", "degenerate_triangles": "Degenerate",
        "duplicate_triangles": "Duplicate", "components": "Components", "edge_m_p50": "Median edge (m)",
        "aspect_ratio_p95": "Aspect ratio P95", "min_angle_deg_p05": "Min angle P05 (°)",
        "gamma_p05": "Gamma P05", "minSICN_p05": "SICN P05", "minSIGE_p05": "SIGE P05",
        "aspect_violations": "Aspect violations", "angle_violations": "Angle violations",
    }
    header = "".join(f"<th>{escape(label)}</th>" for label in columns)
    table_rows = []
    for row in rows:
        name = Path(row["file"]).name
        identity = escape(name)
        if row.get("message"):
            identity += f'<p class="error">{escape(row["message"])}</p>'
        if row.get("settings"):
            identity += f'<details><summary>Mesh settings</summary><pre>{escape(row["settings"])}</pre></details>'
        cells = [f"<td>{identity}</td>"]
        cells.extend(f"<td>{escape(str(_cell(row.get(key))))}</td>" for key in tuple(columns)[1:])
        table_rows.append(f'<tr data-status="{escape(row["status"])}">{"".join(cells)}</tr>')

    report.write_text(f"""<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>NAS mesh quality report</title>
<style>
body {{font:15px system-ui,sans-serif;margin:2rem;color:#132c3d;background:#f5f8fb}}
h1 {{margin-bottom:.3rem}} a {{color:#075985}} .table {{overflow:auto;background:white;border:1px solid #cbd5e1}}
table {{border-collapse:collapse;min-width:100%}} th,td {{padding:.65rem .8rem;border-bottom:1px solid #e2e8f0;text-align:left;white-space:nowrap}}
th {{background:#e7eef6}} tr[data-status$="warning"] {{background:#fffbeb}} tr[data-status="Read error"] {{background:#fff1f2}}
td:first-child {{min-width:16rem;white-space:normal;overflow-wrap:anywhere}} pre {{font-size:.8rem}} .error {{color:#9f1239}}
</style>
<h1>NAS mesh quality</h1>
<p>{len(rows)} files evaluated · Gmsh {escape(gmsh.__version__)} · Lengths in meters</p>
<p><a href="{escape(csv_path.name, quote=True)}">Mesh summary CSV</a> ·
<a href="{escape(elements_path.name, quote=True)}">Element metrics CSV</a></p>
<p>Shape warnings use aspect ratio &gt; {MAX_ASPECT_RATIO:g} or minimum angle &lt; {MIN_ANGLE_DEG:g}°.
RWG edges have two incident triangles. Boundary edges may be intentional.
These geometric metrics do not measure MoM or RCS convergence.</p>
<div class="table"><table><thead><tr>{header}</tr></thead><tbody>{''.join(table_rows)}</tbody></table></div>
</html>""", encoding="utf-8")


def write_mesh_report(nas_paths, report_path, *, settings=None):
    """Evaluate each NAS independently and write an HTML report and two CSVs."""
    paths = [Path(path).resolve() for path in nas_paths]
    if not paths:
        raise ValueError("Select at least one NAS file to evaluate.")
    report = Path(report_path).resolve()
    if report.suffix.lower() != ".html":
        raise ValueError("Report path must end in .html.")
    settings_by_path = {Path(path).resolve(): value for path, value in (settings or {}).items()}
    summary_path = report.with_suffix(".csv")
    elements_path = report.with_suffix(".elements.csv")
    rows = []
    with elements_path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("file", "element_id", "max_edge_m", *ELEMENT_COLUMNS[3:]))
        for path in paths:
            try:
                summary, element_ids, elements = evaluate_nas(path)
            except Exception as error:
                summary = {"file": str(path), "status": "Read error", "message": str(error)}
            else:
                for element_id, *values in zip(element_ids, *(elements[key] for key in ELEMENT_COLUMNS[2:])):
                    writer.writerow((str(path), element_id, *map(_cell, values)))
            if path in settings_by_path:
                summary["settings"] = json.dumps(settings_by_path[path], indent=2, default=str)
            rows.append(summary)
            print(f"{path.name}: {summary['status']}")

    with summary_path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, SUMMARY_COLUMNS)
        writer.writeheader()
        writer.writerows({key: _cell(value) for key, value in row.items()} for row in rows)
    _write_html(report, rows, summary_path, elements_path)
    print(f"Mesh report: {report}")
    return report


def main():
    parser = argparse.ArgumentParser(description="Evaluate the saved geometry of Nastran triangle meshes.")
    parser.add_argument("nas", nargs="+", type=Path, help="One or more .nas input files.")
    parser.add_argument("--report", type=Path, default=Path("mesh_report.html"))
    args = parser.parse_args()
    write_mesh_report(args.nas, args.report)


if __name__ == "__main__":
    main()
