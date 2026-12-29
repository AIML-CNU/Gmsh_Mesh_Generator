"""Create a parametric CAD model with Gmsh and save it as STEP.

Dimensions and rotation centers are in meters. Rotation angles are in
degrees and are applied about the global X, Y, and Z axes in that order.
The shapes are centered on the origin before rotation. For a dihedral,
the origin is the midpoint of the hinge, which lies along the X axis.
An ogive lies along the Z axis with its tip toward +Z and its base open.

The STEP file declares millimeters. Enable Geometry.OCCSewFaces when
importing a dihedral, open cylinder, or zero-thickness ogive to reconnect
its shared edges.

Examples
--------
python make_geometry.py plate plate_1x1.step --length 1 --width 1
python make_geometry.py cylinder cylinder_open.step --radius 0.5 --height 1 --open-top
python make_geometry.py ogive ogive.step --diameter 0.2 --length 0.3
"""

import argparse
from math import cos, isfinite, pi, radians, sin, sqrt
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
    "ogive": ("diameter", "length"),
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


def _add_ogive(diameter, length, thickness):
    """Make an open-base tangent ogive: a sheet, or a solid wall if thickness > 0."""
    occ = gmsh.model.occ
    radius = diameter / 2
    base_z = -length / 2
    # The generating arc is tangent to the Z direction at the base.
    arc_radius = length**2 / diameter + diameter / 4
    center_x = radius - arc_radius
    center = occ.addPoint(center_x, 0, base_z)
    base = occ.addPoint(radius, 0, base_z)
    tip = occ.addPoint(0, 0, base_z + length)
    outer = occ.addCircleArc(base, center, tip)
    profile = [(1, outer)]
    if thickness:
        inner_length = sqrt((radius - thickness) * (2 * arc_radius - radius - thickness))
        inner_base = occ.addPoint(radius - thickness, 0, base_z)
        inner_tip = occ.addPoint(0, 0, base_z + inner_length)
        profile.extend([(1, occ.addCircleArc(inner_tip, center, inner_base)),
                        (1, occ.addLine(inner_base, base))])

    # A full turn can produce a degenerate STEP surface at the tip.
    first = [dt for dt in occ.revolve(profile, 0, 0, 0, 0, 0, 1, pi) if dt[0] == 2]
    second = occ.copy(first)
    occ.rotate(second, 0, 0, 0, 0, 0, 1, pi)
    ogive = first + second
    if thickness:
        shell = occ.addSurfaceLoop([tag for _, tag in ogive], sewing=True)
        ogive = [(3, occ.addVolume([shell]))]

    # Drop construction entities. Gmsh keeps the ones that bound the ogive.
    for lower in range(ogive[0][0] - 1, -1, -1):
        occ.remove(occ.getEntities(lower))
    return ogive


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
    diameter=None,
    thickness=0,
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
        "diameter": diameter,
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
    if shape == "ogive":
        if length <= diameter / 2:
            raise ValueError("Ogive length must be greater than half its diameter.")
        if not 0 <= thickness < diameter / 2:
            raise ValueError("Ogive thickness must be zero (sheet) or less than half its diameter.")
    elif thickness:
        raise ValueError("thickness is only supported for an ogive.")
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
        elif shape == "ogive":
            entities = _add_ogive(**dimensions, thickness=thickness * MM_PER_METER)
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
    for name in ("length", "width", "radius", "side", "height", "width1", "width2", "diameter"):
        parser.add_argument(f"--{name}", type=float, metavar="M")
    parser.add_argument("--angle-deg", type=float, help="Angle between the dihedral panels.")
    parser.add_argument("--thickness", type=float, default=0, metavar="M",
                        help="Ogive wall thickness. Zero (default) makes a sheet.")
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

