"""Generate, evaluate, and preview NAS meshes, or inspect existing meshes.

Open this file in VS Code and run Debug Python File. No arguments are needed.
"""

from pathlib import Path

from evaluate_nas import write_mesh_report
from make_geometry import make_geometry
from tessellate_step import build_mesh_variants, preview_nas_files, tessellate_step


# ------------------------------------------------------------
# Shape settings. Dimensions and the rotation center are in m.
# ------------------------------------------------------------
SHAPE = "cylinder"  # "cylinder" or "ogive"
RADIUS = 0.2
HEIGHT = 0.6
OPEN_TOP = False

OGIVE_DIAMETER = 0.2
OGIVE_LENGTH = 0.3
OGIVE_THICKNESS = 0.0  # Zero makes an open sheet.
OGIVE_TIP_MIN_SIZE_M = 0.003  # Fallback only for curvature sizing with MIN_SIZE_M = 0.

ROTATION_DEG = (0.0, 0.0, 0.0)
ROTATION_CENTER_M = (0.0, 0.0, 0.0)

OUTPUT_DIRECTORY = Path(__file__).resolve().parent / "output"  # STEP, NAS, reports
EVALUATE = True  # Write HTML and CSV quality reports for the NAS files.
VIEW = True  # Preview the new NAS files after export.
VIEW_VARIANT = "all"  # "all", one variant name, or None for the last variant.
EXISTING_NAS_GLOB = None  # Set e.g. "cylinder_r_0.2_h_0.6_open_*.nas" to use saved files.


def main():
    """Use existing NAS files or generate them, then evaluate and preview."""
    OUTPUT_DIRECTORY.mkdir(exist_ok=True)
    if EXISTING_NAS_GLOB is not None:
        paths = sorted(path for path in OUTPUT_DIRECTORY.glob(EXISTING_NAS_GLOB) if path.is_file())
        if not paths:
            raise FileNotFoundError(f"No files matching {EXISTING_NAS_GLOB!r} in {OUTPUT_DIRECTORY}")
        if EVALUATE:
            write_mesh_report(paths, OUTPUT_DIRECTORY / "nas_mesh_report.html")
        if VIEW:
            preview_nas_files(paths)
        return

    if SHAPE == "cylinder":
        top = "open" if OPEN_TOP else "closed"
        stem = f"cylinder_r_{RADIUS}_h_{HEIGHT}_{top}"
        dimensions = dict(radius=RADIUS, height=HEIGHT, open_top=OPEN_TOP)
        sew_faces = OPEN_TOP
        variants = build_mesh_variants()
    elif SHAPE == "ogive":
        stem = f"ogive_d_{OGIVE_DIAMETER}_l_{OGIVE_LENGTH}_t_{OGIVE_THICKNESS}"
        dimensions = dict(diameter=OGIVE_DIAMETER, length=OGIVE_LENGTH, thickness=OGIVE_THICKNESS)
        sew_faces = OGIVE_THICKNESS == 0
        variants = build_mesh_variants(curvature_floor_m=OGIVE_TIP_MIN_SIZE_M)
    else:
        raise ValueError('SHAPE must be "cylinder" or "ogive".')

    path = make_geometry(
        SHAPE,
        OUTPUT_DIRECTORY / f"{stem}.step",
        **dimensions,
        rotation_deg=ROTATION_DEG,
        rotation_center_m=ROTATION_CENTER_M,
        overwrite=True,
    )
    outputs = tessellate_step(
        path,
        OUTPUT_DIRECTORY,
        variants,
        sew_faces=sew_faces,
        view_variant=VIEW_VARIANT,
    )
    if EVALUATE:
        write_mesh_report(
            outputs.values(),
            OUTPUT_DIRECTORY / f"{path.stem}_mesh_report.html",
            settings={nas_path: variants[name] for name, nas_path in outputs.items()},
        )
    if VIEW:
        if VIEW_VARIANT == "all":
            preview_nas_files(outputs.values())
        else:
            name = VIEW_VARIANT if VIEW_VARIANT is not None else next(reversed(outputs))
            preview_nas_files([outputs[name]])


if __name__ == "__main__":
    main()

