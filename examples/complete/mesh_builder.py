"""Builds the air mesh of a lateral comb-drive actuator for comb_drive_example.f90.

The device is a planar (plan-view) model.  A 200 um by 100 um sled carries
rotor comb fingers on its +x face and is suspended by four folded flexures
attached at its corners.  Stator comb fingers, fixed to a backbone, interdigitate
with the rotor fingers across a 2 um gap.  The conductors are excluded from
the mesh; the air surrounding them is meshed with second-order triangles, and
each conductor boundary is a named one-dimensional physical group.

Geometry is built and meshed in micrometers.  The solver is unit agnostic, and
keeping the coordinates near unity improves the scaling of the linear system.
Physical group names must match those used in comb_drive_example.f90.

Usage:
    python mesh_builder.py [--output comb_drive.msh] [--gui]
"""
import argparse
import os

import gmsh

# Geometry, in micrometers.  The sled is centered on the origin.
SLED_LENGTH = 200.0
SLED_WIDTH = 100.0
FINGER_WIDTH = 4.0
FINGER_GAP = 2.0
ROTOR_FINGERS = 8
COMB_LENGTH = 25.0
OVERLAP = 15.0
BACKBONE_WIDTH = 10.0
FLEXURE_WIDTH = 2.0
FLEXURE_LENGTH = 50.0
FLEXURE_STANDOFF = 2.0
PAD_SIZE = (10.0, 8.0)
PADDING = 200.0

# Target element sizes, in micrometers.
H_MIN = 0.8
H_MAX = 40.0
NEAR_DISTANCE = 2.5
FAR_DISTANCE = 50.0

# Physical group tags.  These are referenced by name in the Fortran driver.
STATOR = 1
ROTOR = 2
OUTER = 3
AIR = 4


def rect(x0, x1, y0, y1):
    """Returns the tag of an axis-aligned rectangle with the given bounds."""
    return gmsh.model.occ.addRectangle(min(x0, x1), min(y0, y1), 0.0,
                                       abs(x1 - x0), abs(y1 - y0))


def mirrored(bounds, sx, sy):
    """Mirrors (x0, x1, y0, y1) bounds about the x axis if sx < 0 and about
    the y axis if sy < 0, returning sorted bounds."""
    x0, x1, y0, y1 = bounds
    return (min(sx * x0, sx * x1), max(sx * x0, sx * x1),
            min(sy * y0, sy * y1), max(sy * y0, sy * y1))


def conductor_bounds():
    """Returns the (x0, x1, y0, y1) bounds of each rotor and stator rectangle.

    The rotor is the sled, its comb fingers, and the folded flexures with
    their anchors.  The stator is the backbone and its comb fingers.
    """
    half_x = 0.5 * SLED_LENGTH
    half_y = 0.5 * SLED_WIDTH
    comb_x0 = half_x
    stator_x0 = comb_x0 + COMB_LENGTH - OVERLAP
    stator_x1 = stator_x0 + COMB_LENGTH
    backbone_x1 = stator_x1 + BACKBONE_WIDTH
    pitch = FINGER_WIDTH + FINGER_GAP

    # Fingers alternate stator, rotor, stator, ... across the sled height.
    rotor = [(-half_x, half_x, -half_y, half_y)]
    stator = [(stator_x1, backbone_x1, -half_y, half_y)]
    for k in range(2 * ROTOR_FINGERS + 1):
        y0 = -half_y + k * pitch
        y1 = y0 + FINGER_WIDTH
        if k % 2 == 1:
            rotor.append((comb_x0, comb_x0 + COMB_LENGTH, y0, y1))
        else:
            stator.append((stator_x0, stator_x1, y0, y1))

    # Folded flexure and anchor for the top-right corner, mirrored to the
    # other three corners.
    fw = FLEXURE_WIDTH
    fl = FLEXURE_LENGTH
    standoff = FLEXURE_STANDOFF
    corner = [
        (half_x - fw, half_x, half_y, half_y + fl),
        (half_x - 12.0, half_x, half_y + fl, half_y + fl + fw),
        (half_x - 10.0 - fw, half_x - 10.0, half_y + standoff,
         half_y + standoff + fl),
        (half_x - 10.0 - PAD_SIZE[0], half_x - 10.0,
         half_y + standoff, half_y + standoff + PAD_SIZE[1]),
    ]
    for sx in (-1.0, 1.0):
        for sy in (-1.0, 1.0):
            rotor.extend(mirrored(b, sx, sy) for b in corner)
    return rotor, stator


def build_geometry():
    """Creates the air domain as the padded box minus the conductors.

    Returns the rotor bounds, the stator bounds, and the air surface tags.
    """
    rotor, stator = conductor_bounds()
    conductors = rotor + stator
    x_min = min(b[0] for b in conductors)
    x_max = max(b[1] for b in conductors)
    y_min = min(b[2] for b in conductors)
    y_max = max(b[3] for b in conductors)
    box = rect(x_min - PADDING, x_max + PADDING,
               y_min - PADDING, y_max + PADDING)
    tools = [(2, rect(*b)) for b in conductors]
    air, _ = gmsh.model.occ.cut([(2, box)], tools, removeObject=True,
                                removeTool=True)
    gmsh.model.occ.synchronize()
    return rotor, stator, [tag for _, tag in air]


def boundary_curves(surfaces):
    """Returns the sorted curve tags bounding the given surface tags."""
    dimtags = gmsh.model.getBoundary([(2, s) for s in surfaces],
                                     combined=False, oriented=False,
                                     recursive=False)
    return sorted({abs(tag) for _, tag in dimtags})


def on_outline(point, bounds):
    """Returns True if the point lies on the outline of the rectangle."""
    x, y = point
    x0, x1, y0, y1 = bounds
    tol = 1.0e-6
    in_x = x0 - tol <= x <= x1 + tol
    in_y = y0 - tol <= y <= y1 + tol
    on_x = abs(x - x0) < tol or abs(x - x1) < tol
    on_y = abs(y - y0) < tol or abs(y - y1) < tol
    return in_x and in_y and (on_x or on_y)


def add_physical_groups(rotor, stator, air):
    """Names the air boundaries as stator, rotor, or outer boundaries.

    Each air boundary curve is classified by its midpoint, which must lie on
    the outline of a rotor or stator rectangle to be an electrode boundary.
    Returns the electrode curve tags.
    """
    gmsh.model.occ.synchronize()
    stator_curves, rotor_curves, outer_curves = [], [], []
    for curve in boundary_curves(air):
        x, y, _ = gmsh.model.occ.getCenterOfMass(1, curve)
        if any(on_outline((x, y), b) for b in rotor):
            rotor_curves.append(curve)
        elif any(on_outline((x, y), b) for b in stator):
            stator_curves.append(curve)
        else:
            outer_curves.append(curve)
    gmsh.model.addPhysicalGroup(1, stator_curves, STATOR,
                                name="stator_electrode")
    gmsh.model.addPhysicalGroup(1, rotor_curves, ROTOR,
                                name="rotor_electrode")
    gmsh.model.addPhysicalGroup(1, outer_curves, OUTER, name="outer")
    gmsh.model.addPhysicalGroup(2, air, AIR, name="air")
    return sorted(stator_curves + rotor_curves)


def set_mesh_size(conductor_curves):
    """Refines the mesh near the conductors with a distance-based field."""
    field = gmsh.model.mesh.field
    distance = field.add("Distance")
    field.setNumbers(distance, "CurvesList", conductor_curves)
    field.setNumber(distance, "Sampling", 100)
    threshold = field.add("Threshold")
    field.setNumber(threshold, "InField", distance)
    field.setNumber(threshold, "SizeMin", H_MIN)
    field.setNumber(threshold, "SizeMax", H_MAX)
    field.setNumber(threshold, "DistMin", NEAR_DISTANCE)
    field.setNumber(threshold, "DistMax", FAR_DISTANCE)
    field.setAsBackgroundMesh(threshold)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    here = os.path.dirname(os.path.abspath(__file__))
    parser.add_argument(
        "--output",
        default=os.path.join(here, "output", "comb_drive.msh"),
        help="the mesh file to write")
    parser.add_argument("--gui", action="store_true",
                        help="show the mesh in the Gmsh GUI")
    args = parser.parse_args()

    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 1)
        gmsh.model.add("comb_drive")
        rotor, stator, air = build_geometry()
        conductor_curves = add_physical_groups(rotor, stator, air)
        set_mesh_size(conductor_curves)
        gmsh.option.setNumber("Mesh.ElementOrder", 2)
        gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
        gmsh.option.setNumber("Mesh.Binary", 0)
        gmsh.model.mesh.generate(2)

        os.makedirs(os.path.dirname(os.path.abspath(args.output)),
                    exist_ok=True)
        gmsh.write(args.output)
        print("Wrote", os.path.abspath(args.output))

        if args.gui:
            gmsh.fltk.run()
    finally:
        gmsh.finalize()


if __name__ == "__main__":
    main()
