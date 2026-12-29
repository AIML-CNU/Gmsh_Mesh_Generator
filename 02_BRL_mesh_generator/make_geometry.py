"""Create a parametric CAD model with Gmsh and save it as STEP.

Dimensions and rotation centers are in meters. Rotation angles are in
degrees and are applied about the global X, Y, and Z axes in that order.
The shapes are centered on the origin before rotation. For a dihedral,
the origin is the midpoint of the hinge, which lies along the X axis.

The STEP file declares millimeters. Enable Geometry.OCCSewFaces when
importing a dihedral or open cylinder to reconnect its shared edges.

Examples
--------
python make_geometry.py plate plate_1x1.step --length 1 --width 1
python make_geometry.py cylinder cylinder_open.step --radius 0.5 --height 1 --open-top
"""

import argparse
from math import cos, isfinite, radians, sin
from pathlib import Path
from shutil import copyfileobj
from uuid import uuid4

import gmsh


SHAPE_PARAMETERS = {
    "plate": ("length", "width"),
    "sphere": ("radius",),
    "cube": ("side",),
    "dihedral": ("length", "width1", "width2", "angle_deg"),
    "cylinder": ("radius", "height"),
}

# OpenCASCADE's STEP writer stores its geometry in millimeters.
MM_PER_METER = 1000.0


def _add_dihedral(length, width1, width2, angle_deg):
    """Make two plane surfaces that share a single edge along the X axis."""
    occ = gmsh.model.occ
    half = length / 2
    angle = radians(angle_deg)
    left = occ.addPoint(-half, 0, 0)
    right = occ.addPoint(half, 0, 0)
    hinge = occ.addLine(left, right)

    a = occ.addPoint(-half, width1, 0)
    b = occ.addPoint(half, width1, 0)
    first = occ.addCurveLoop([
        hinge, occ.addLine(right, b), occ.addLine(b, a), occ.addLine(a, left),
    ])

    y = width2 * cos(angle)
    z = width2 * sin(angle)
    c = occ.addPoint(-half, y, z)
    d = occ.addPoint(half, y, z)
    second = occ.addCurveLoop([
        -hinge, occ.addLine(left, c), occ.addLine(c, d), occ.addLine(d, right),
    ])
    return [(2, occ.addPlaneSurface([first])), (2, occ.addPlaneSurface([second]))]


def _add_cylinder(radius, height, open_top):
    occ = gmsh.model.occ
    half = height / 2
    solid = (3, occ.addCylinder(0, 0, -half, 0, 0, height, radius))
    if not open_top:
        return [solid]

    occ.synchronize()
    faces = gmsh.model.getBoundary([solid], oriented=False)
    top = max(faces, key=lambda face: occ.getCenterOfMass(*face)[2])
    occ.remove([solid], recursive=False)
    occ.remove([top], recursive=False)
    return [face for face in faces if face != top]


def make_geometry(
    shape,
    output_path,
    *,
    length=None,
    width=None,
    radius=None,
    side=None,
    height=None,
    width1=None,
    width2=None,
    angle_deg=None,
    open_top=False,
    rotation_deg=(0, 0, 0),
    rotation_center_m=(0, 0, 0),
    overwrite=False,
):
    """Create one STEP file, replacing an existing file only when requested."""
    if shape not in SHAPE_PARAMETERS:
        raise ValueError(f"Unknown shape {shape!r}. Choose from {', '.join(SHAPE_PARAMETERS)}.")

    parameters = {
        "length": length, "width": width, "radius": radius, "side": side,
        "height": height, "width1": width1, "width2": width2, "angle_deg": angle_deg,
    }
    required = SHAPE_PARAMETERS[shape]
    for name, value in parameters.items():
        if name in required:
            if value is None or isinstance(value, bool) or not isfinite(value) or value <= 0:
                raise ValueError(f"{shape} requires a positive, finite {name}.")
        elif value is not None:
            raise ValueError(f"{shape} does not use {name}.")

    if shape == "dihedral" and angle_deg >= 180:
        raise ValueError("Dihedral angle_deg must be strictly between 0 and 180.")
    if open_top and shape != "cylinder":
        raise ValueError("open_top is only supported for a cylinder.")
    if len(rotation_deg) != 3 or not all(isfinite(value) for value in rotation_deg):
        raise ValueError("rotation_deg must contain three finite X, Y, Z angles.")
    if len(rotation_center_m) != 3 or not all(isfinite(value) for value in rotation_center_m):
        raise ValueError("rotation_center_m must contain three finite coordinates.")

    output_path = Path(output_path)
    if output_path.suffix.lower() not in (".step", ".stp"):
        raise ValueError("The output file extension must be .step or .stp.")
    if not output_path.parent.is_dir():
        raise FileNotFoundError(f"Output directory does not exist: {output_path.parent}")
    if output_path.exists() and not overwrite:
        raise FileExistsError(output_path)
    if gmsh.isInitialized():
        raise RuntimeError("make_geometry requires its own Gmsh session.")

    dimensions = {
        name: parameters[name] * MM_PER_METER for name in required if name != "angle_deg"
    }
    center = tuple(value * MM_PER_METER for value in rotation_center_m)
    temporary_path = output_path.with_name(f".{uuid4().hex}.step")

    # ------------------------------------------------------------
    # Build and rotate the OpenCASCADE geometry.
    # ------------------------------------------------------------
    gmsh.initialize(readConfigFiles=False)
    try:
        gmsh.model.add(shape)
        occ = gmsh.model.occ
        if shape == "plate":
            x, y = dimensions["length"], dimensions["width"]
            entities = [(2, occ.addRectangle(-x / 2, -y / 2, 0, x, y))]
        elif shape == "sphere":
            entities = [(3, occ.addSphere(0, 0, 0, dimensions["radius"]))]
        elif shape == "cube":
            edge = dimensions["side"]
            entities = [(3, occ.addBox(-edge / 2, -edge / 2, -edge / 2, edge, edge, edge))]
        elif shape == "dihedral":
            entities = _add_dihedral(**dimensions, angle_deg=angle_deg)
        else:
            entities = _add_cylinder(**dimensions, open_top=open_top)

        axes = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
        for axis, angle in zip(axes, rotation_deg):
            if angle:
                occ.rotate(entities, *center, *axis, radians(angle))
        occ.synchronize()

        # Write to a sibling first. Publish only after Gmsh completes the export.
        gmsh.write(str(temporary_path.resolve()))
        if overwrite:
            temporary_path.replace(output_path)
        else:
            with temporary_path.open("rb") as source:
                with output_path.open("xb") as destination:
                    try:
                        copyfileobj(source, destination)
                        destination.flush()
                    except BaseException:
                        destination.close()
                        output_path.unlink()
                        raise
    finally:
        gmsh.finalize()
        temporary_path.unlink(missing_ok=True)

    return output_path


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("shape", choices=SHAPE_PARAMETERS)
    parser.add_argument("output_path", type=Path)
    for name in ("length", "width", "radius", "side", "height", "width1", "width2"):
        parser.add_argument(f"--{name}", type=float, metavar="M")
    parser.add_argument("--angle-deg", type=float, help="Angle between the dihedral panels.")
    parser.add_argument("--open-top", action="store_true", help="Omit the cylinder's top cap.")
    parser.add_argument("--rotation-deg", type=float, nargs=3, default=(0, 0, 0), metavar=("X", "Y", "Z"))
    parser.add_argument("--rotation-center-m", type=float, nargs=3, default=(0, 0, 0), metavar=("X", "Y", "Z"))
    try:
        output = make_geometry(**vars(parser.parse_args()))
    except (ValueError, OSError, RuntimeError) as error:
        parser.error(str(error))
    print(f"Saved STEP: {output}")


if __name__ == "__main__":
    main()

