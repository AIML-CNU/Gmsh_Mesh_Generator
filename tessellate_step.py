"""Generate several first-order Nastran surface meshes from one STEP file."""

from itertools import product
from math import acos, ceil, degrees, floor, inf, isfinite, nextafter, sqrt
from pathlib import Path
from uuid import uuid4

import gmsh
import numpy as np


MAX_PREVIEW_MESHES = 40

# ------------------------------------------------------------
# Wavelength limit on the requested mesh size.
# ------------------------------------------------------------
# Frequency used only for mesh sizing. It is NOT the MoM solver frequency:
# keep the MESH_ prefix and set the two values separately.
MESH_FREQUENCY_HZ = 1.0e9
# The requested size never exceeds the free-space wavelength divided by this.
MESH_ELEMENTS_PER_WAVELENGTH = 10
SPEED_OF_LIGHT_M_S = 299792458.0

# ------------------------------------------------------------
# Mesh parameter sweep. All lengths are in meters.
# ------------------------------------------------------------
# Global upper bound on Gmsh's requested size, not on measured edge lengths.
# Values above the wavelength limit are reduced to that limit.
SIZE_M = tuple(round(0.1 + i * (0.50 - 0.01) / 10, 12) for i in range(2))  
# Lower bound on the requested size. Zero leaves the lower bound disabled.
MIN_SIZE_M = (0.0,)
# Curvature-based sizing: 0 disables it; larger values request more elements
# per full turn and therefore smaller elements where the CAD curves strongly.
CURVATURE_ELEMENTS_PER_TURN = (0, 48)
# Gmsh surface algorithms: 6 = Frontal-Delaunay, 5 = Delaunay.
ALGORITHMS = (6,)
SEEDS = (1,)

# Add edge-refined variants alongside cases without edge refinement.
USE_EDGE_REFINEMENT = True
# Refine open boundaries (e.g. a plate rim) and/or sharp shared CAD edges.
REFINE_OPEN_BOUNDARIES = True
REFINE_CREASES = True
# Near-edge requested size and the width over which it stays constant.
EDGE_SIZE_M = (0.005,)
EDGE_FINE_DISTANCE_M = (0.01,)
# Additional distance over which the size returns to the global value.
EDGE_TRANSITION_DISTANCE_M = (0.035,)
# Minimum angle between the tangent planes of adjacent CAD faces.
CREASE_ANGLE_DEG = (25,)


def _wavelength_size_limit():
    """Return the largest requested size allowed at MESH_FREQUENCY_HZ, in meters."""
    if not isfinite(MESH_FREQUENCY_HZ) or MESH_FREQUENCY_HZ <= 0:
        raise ValueError("MESH_FREQUENCY_HZ must be positive and finite.")
    if not isfinite(MESH_ELEMENTS_PER_WAVELENGTH) or MESH_ELEMENTS_PER_WAVELENGTH <= 0:
        raise ValueError("MESH_ELEMENTS_PER_WAVELENGTH must be positive and finite.")
    limit = SPEED_OF_LIGHT_M_S / MESH_FREQUENCY_HZ / MESH_ELEMENTS_PER_WAVELENGTH
    if not isfinite(limit * 1e6) or limit < 1e-6:
        raise ValueError("The wavelength size limit must be finite and at least 1 micrometer.")
    return floor(limit * 1e6) / 1e6  # Round down to 1 um so the limit is never exceeded.


def build_mesh_variants(*, curvature_floor_m=0.0):
    """Construct deterministic names and settings from the sweep axes."""
    variants = {}
    limit = _wavelength_size_limit()
    sizes = dict.fromkeys(min(size, limit) for size in SIZE_M)  # Drop sizes that became equal.
    for size, minimum, curvature, algorithm, seed in product(
        sizes, MIN_SIZE_M, CURVATURE_ELEMENTS_PER_TURN, ALGORITHMS, SEEDS,
    ):
        if curvature and minimum == 0:
            # At an ogive tip the curvature radius approaches zero.
            minimum = min(curvature_floor_m, size)
        name = f"h_{size}_min_{minimum}_curv_{curvature}_alg_{algorithm}_seed_{seed}".replace(".", "p")
        settings = {
            "mesh_frequency_hz": MESH_FREQUENCY_HZ,
            "mesh_elements_per_wavelength": MESH_ELEMENTS_PER_WAVELENGTH,
            "size_m": size,
            "min_size_m": minimum,
            "curvature_elements_per_turn": curvature,
            "algorithm": algorithm,
            "seed": seed,
        }
        variants[name] = settings
    if USE_EDGE_REFINEMENT:
        for name, settings in tuple(variants.items()):
            for edge_size, distance, transition, angle in product(
                EDGE_SIZE_M, EDGE_FINE_DISTANCE_M, EDGE_TRANSITION_DISTANCE_M, CREASE_ANGLE_DEG,
            ):
                if not settings["min_size_m"] <= edge_size < settings["size_m"]:
                    continue
                suffix = f"edge_{edge_size}_d_{distance}_tr_{transition}_a_{angle}".replace(".", "p")
                variants[f"{name}_{suffix}"] = {
                    **settings,
                    "edge_refinement": {
                        "size_m": edge_size,
                        "fine_distance_m": distance,
                        "transition_m": transition,
                        "crease_angle_deg": angle,
                        "open_boundaries": REFINE_OPEN_BOUNDARIES,
                        "creases": REFINE_CREASES,
                    },
                }
    return variants


MESH_VARIANTS = build_mesh_variants()


def _import_step_in_meters(step_path, sew_faces):
    """Import in millimeters, then explicitly scale the CAD to meters."""
    gmsh.model.add(step_path.stem)
    gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
    gmsh.option.setNumber("Geometry.OCCSewFaces", int(sew_faces))
    occ = gmsh.model.occ
    occ.importShapes(str(step_path), highestDimOnly=False)
    occ.synchronize()

    solids = gmsh.model.getEntities(3)
    faces = gmsh.model.getEntities(2)
    if not faces:
        raise ValueError(f"No CAD surfaces found in {step_path}")
    solid_faces = set(gmsh.model.getBoundary(solids, combined=False, oriented=False))
    roots = solids + [face for face in faces if face not in solid_faces]
    occ.dilate(roots, 0, 0, 0, 0.001, 0.001, 0.001)
    occ.synchronize()


def _refinement_curves(open_boundaries, creases, minimum_angle):
    """Find open CAD boundaries and creases, while skipping smooth CAD seams."""
    model = gmsh.model
    selected = set()
    if open_boundaries:
        solid_faces = set(model.getBoundary(model.getEntities(3), combined=False, oriented=False))
        sheets = [face for face in model.getEntities(2) if face not in solid_faces]
        selected.update(abs(tag) for _, tag in model.getBoundary(
            sheets, combined=True, oriented=False,
        ) if model.getType(1, abs(tag)) != "Unknown")
    if creases:
        for _, tag in model.getEntities(1):
            adjacent, _ = model.getAdjacencies(1, tag)
            faces = sorted(set(adjacent))
            if len(faces) > 2:
                selected.add(tag)
            elif len(faces) == 2 and tag not in selected:
                low, high = model.getParametrizationBounds(1, tag)
                for fraction in (0.25, 0.5, 0.75):
                    parameter = low[0] + (high[0] - low[0]) * fraction
                    point = model.getValue(1, tag, [parameter])
                    normals = [model.getNormal(face, model.getParametrization(2, face, point))
                               for face in faces]
                    normal_dot = abs(sum(a * b for a, b in zip(*normals)))
                    if degrees(acos(min(1.0, normal_dot))) >= minimum_angle:
                        selected.add(tag)
                        break
    return sorted(selected)


def _edge_field(field, settings, minimum, size):
    """Make a threshold field based on distance from selected CAD edges."""
    edge_size = float(settings["size_m"])
    fine_distance = float(settings["fine_distance_m"])
    transition = float(settings["transition_m"])
    angle = float(settings["crease_angle_deg"])
    if not isfinite(edge_size) or not 0 < edge_size < size or edge_size < minimum:
        raise ValueError("Edge size_m must be positive, above or at min_size_m, and smaller than size_m.")
    if not isfinite(fine_distance) or fine_distance < 0 or not isfinite(transition) or transition < 0:
        raise ValueError("Edge distances must be finite and nonnegative.")
    if not isfinite(angle) or not 0 < angle <= 90:
        raise ValueError("crease_angle_deg must be greater than 0 and at most 90.")

    curves = _refinement_curves(settings.get("open_boundaries", True), settings.get("creases", True), angle)
    if not curves:
        print("Edge refinement: no matching CAD edges.")
        return None

    distance = field.add("Distance")
    field.setNumbers(distance, "CurvesList", curves)
    field.setNumber(distance, "Sampling", 200)
    threshold = field.add("Threshold")
    field.setNumber(threshold, "InField", distance)
    field.setNumber(threshold, "SizeMin", edge_size)
    field.setNumber(threshold, "SizeMax", size)
    field.setNumber(threshold, "DistMin", fine_distance)
    field.setNumber(threshold, "DistMax", max(fine_distance + transition, nextafter(fine_distance, inf)))
    print(f"Edge refinement: {len(curves)} CAD edges.")
    return threshold


def _configure_mesh(settings):
    """Apply global, curvature, and edge sizes."""
    size = float(settings["size_m"])
    if not isfinite(size) or size <= 0:
        raise ValueError("size_m must be positive and finite.")
    if "boxes" in settings:
        raise ValueError("Box refinement is no longer supported.")
    size = min(size, _wavelength_size_limit())  # Also enforce the cap for custom variants.
    minimum = float(settings.get("min_size_m", 0))
    if not isfinite(minimum) or not 0 <= minimum <= size:
        raise ValueError("min_size_m must be between zero and size_m.")
    curvature = settings.get("curvature_elements_per_turn", 0)
    if not isinstance(curvature, int) or not 0 <= curvature:
        raise ValueError("curvature_elements_per_turn must be a nonnegative integer.")
    options = {
        "Algorithm": settings.get("algorithm", 6),
        "RandomSeed": settings.get("seed", 1),
        "MeshSizeMin": minimum,
        "MeshSizeMax": size,
        "MeshSizeFromPoints": 0,
        "MeshSizeFromCurvature": curvature,
        "MeshSizeExtendFromBoundary": 0,
        "ElementOrder": 1,
        "RecombineAll": 0,
        "Smoothing": 0,
        "BdfFieldFormat": 2,
        "SaveAll": 0,
    }
    for name, value in options.items():
        gmsh.option.setNumber(f"Mesh.{name}", value)

    if "edge_refinement" in settings:
        field = gmsh.model.mesh.field
        edge = _edge_field(field, settings["edge_refinement"], minimum, size)
        if edge is not None:
            field.setAsBackgroundMesh(edge)


def _write_nas(output):
    """Replace the destination only after Gmsh has finished writing the NAS."""
    temporary = output.with_name(f".{uuid4().hex}.nas")
    try:
        gmsh.write(str(temporary))
        return temporary.replace(output)
    finally:
        temporary.unlink(missing_ok=True)


def preview_nas_files(nas_paths):
    """Open saved NAS meshes in one Gmsh window at the same display scale."""
    paths = [Path(path).resolve() for path in nas_paths]
    if not paths:
        raise ValueError("Select at least one NAS to preview.")
    if len(paths) > MAX_PREVIEW_MESHES:
        raise ValueError(
            f"The comparison window supports up to {MAX_PREVIEW_MESHES} NAS files; "
            f"{len(paths)} were selected. Use a narrower EXISTING_NAS_GLOB or select one VIEW_VARIANT."
        )
    if any(path.suffix.lower() != ".nas" or not path.is_file() for path in paths):
        raise ValueError("Preview requires existing .nas files.")
    if gmsh.isInitialized():
        raise RuntimeError("preview_nas_files requires its own Gmsh session.")

    gmsh.initialize(readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        if len(paths) == 1:
            gmsh.open(str(paths[0]))
        else:
            _build_comparison_view(paths)
        gmsh.option.setNumber("Mesh.SurfaceEdges", 1)
        gmsh.option.setNumber("Mesh.SurfaceFaces", 1)
        gmsh.fltk.run()
    finally:
        gmsh.finalize()


def _build_comparison_view(paths):
    """Load the triangles and translate copies into a labeled grid."""
    meshes = []
    for path in paths:
        gmsh.clear()
        gmsh.open(str(path))
        node_tags, coordinates, _ = gmsh.model.mesh.getNodes()
        types, _, connectivity = gmsh.model.mesh.getElements(2)
        if set(types) != {2} or not len(node_tags) or not len(connectivity[0]):
            raise ValueError(f"No first-order surface triangles to preview: {path}")
        order = np.argsort(node_tags)
        triangles = np.searchsorted(node_tags[order], connectivity[0]).reshape(-1, 3)
        points = coordinates.reshape(-1, 3)[order]
        meshes.append((points, triangles))

    gmsh.clear()
    gmsh.model.add("NAS mesh comparison")
    label_view = gmsh.view.add("Mesh labels")
    spacing = 1.8 * max(np.ptp(points, axis=0).max() for points, _ in meshes)
    if spacing == 0:
        spacing = 1.0
    columns = min(len(meshes), ceil(sqrt(1.5 * len(meshes))))
    font_size = "10" if columns > 5 else "13"
    next_node_tag = 1
    for index, ((points, triangles), path) in enumerate(zip(meshes, paths)):
        row, column = divmod(index, columns)
        offset = np.array([column * spacing, -row * spacing, 0.0])
        center = (points.min(axis=0) + points.max(axis=0)) / 2
        entity = gmsh.model.addDiscreteEntity(2)
        tags = np.arange(next_node_tag, next_node_tag + len(points))
        gmsh.model.mesh.addNodes(2, entity, tags, (points - center + offset).ravel())
        gmsh.model.mesh.addElementsByType(entity, 2, [], tags[triangles].ravel())
        next_node_tag += len(points)

        label = f"{index + 1}  |  {len(triangles):,} triangles"
        position = offset + [0, -0.43 * spacing, 0]
        gmsh.view.addListDataString(label_view, position, [label], ["Align", "Center", "FontSize", font_size])
        print(f"{index + 1}: {path.name} ({len(triangles):,} triangles)")

    gmsh.view.option.setNumber(label_view, "ShowScale", 0)
    gmsh.option.setNumber("General.Trackball", 0)
    gmsh.option.setNumber("General.RotationX", 36)


def tessellate_step(step_path, output_directory, variants=MESH_VARIANTS, *,
                    sew_faces=False, view=False, view_variant=None):
    """Save one NAS per variant and optionally view one or all saved meshes."""
    step_path = Path(step_path).resolve()
    output_directory = Path(output_directory).resolve()
    if step_path.suffix.lower() not in (".step", ".stp") or not step_path.is_file():
        raise ValueError(f"Select an existing .step or .stp file: {step_path}")
    if not output_directory.is_dir():
        raise FileNotFoundError(f"Output directory does not exist: {output_directory}")
    if not variants or any(not name or not name.replace("_", "").replace("-", "").isalnum()
                           for name in variants):
        raise ValueError("Use nonempty variant names containing letters, digits, hyphens, or underscores.")
    if view_variant not in (None, "all") and view_variant not in variants:
        raise ValueError(f"Unknown view_variant: {view_variant}")
    if gmsh.isInitialized():
        raise RuntimeError("tessellate_step requires its own Gmsh session.")

    print(f"Mesh size limit: {_wavelength_size_limit()} m "
          f"(wavelength/{MESH_ELEMENTS_PER_WAVELENGTH} at {MESH_FREQUENCY_HZ / 1e9:g} GHz)")
    outputs = {}
    gmsh.initialize(readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        for name, settings in variants.items():
            gmsh.clear()
            _import_step_in_meters(step_path, sew_faces)
            _configure_mesh(settings)
            for _, tag in gmsh.model.getEntities(2):
                gmsh.model.addPhysicalGroup(2, [tag], tag)
            gmsh.model.mesh.generate(2)

            types, tags, _ = gmsh.model.mesh.getElements(2)
            triangle_count = sum(len(block) for block in tags)
            if set(types) != {2} or not triangle_count:
                raise RuntimeError(f"{name}: expected a nonempty first-order triangle mesh.")

            path = _write_nas(output_directory / f"{step_path.stem}_{name}.nas")
            outputs[name] = path
            print(f"{name}: {triangle_count} triangles -> {path}")

    finally:
        gmsh.finalize()

    if view:
        if view_variant == "all":
            preview_nas_files(outputs.values())
        else:
            name = view_variant if view_variant is not None else next(reversed(outputs))
            preview_nas_files([outputs[name]])

    return outputs

