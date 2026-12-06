"""Visualize the comb-drive solution in ParaView.

Run with pvpython from the repository root after comb_drive_example:

    pvpython examples/complete/analyze_comb_drive.py
"""

import argparse
import os

from paraview.simple import (
    Calculator,
    ColorBy,
    GetActiveViewOrCreate,
    GetColorTransferFunction,
    Hide,
    Render,
    SaveScreenshot,
    Show,
    XMLUnstructuredGridReader,
)


def parse_args():
    here = os.path.dirname(os.path.abspath(__file__))
    default_dir = os.path.join(here, "output")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", default=os.path.join(default_dir, "comb_drive.vtu"))
    parser.add_argument("--output-dir", default=default_dir)
    return parser.parse_args()


def show_field(view, source, name, path, zoom_bounds=None):
    display = Show(source, view)
    ColorBy(display, ("POINTS", name))
    display.RescaleTransferFunctionToDataRange(True, False)
    display.SetScalarBarVisibility(view, True)
    lut = GetColorTransferFunction(name)
    lut.ApplyPreset("Turbo", True)
    view.OrientationAxesVisibility = 0
    view.CameraParallelProjection = 1
    if zoom_bounds is not None:
        x0, x1, y0, y1 = zoom_bounds
        view.CameraFocalPoint = [0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.0]
        view.CameraPosition = [0.5 * (x0 + x1), 0.5 * (y0 + y1), 500.0]
        view.CameraViewUp = [0.0, 1.0, 0.0]
        view.CameraParallelScale = 0.5 * max(x1 - x0, y1 - y0)
    else:
        view.ResetCamera()
    Render(view)
    SaveScreenshot(path, view, ImageResolution=[1400, 900])
    Hide(source, view)


def main():
    args = parse_args()
    os.makedirs(args.output_dir, exist_ok=True)

    reader = XMLUnstructuredGridReader(FileName=[args.input])
    reader.UpdatePipeline()
    info = reader.GetDataInformation()
    bounds = info.GetBounds()
    print("Domain bounds (um): x [%.2f, %.2f], y [%.2f, %.2f]" % (
        bounds[0], bounds[1], bounds[2], bounds[3]))

    magnitude = Calculator(Input=reader)
    magnitude.ResultArrayName = "electric_field_magnitude"
    magnitude.Function = "mag(electric_field)"
    magnitude.UpdatePipeline()

    rng = magnitude.PointData["electric_field_magnitude"].GetRange()
    print("Potential range (V): %.3f to %.3f" % (
        reader.PointData["potential"].GetRange()[0],
        reader.PointData["potential"].GetRange()[1]))
    print("|E| range (V/um): %.4g to %.4g" % (rng[0], rng[1]))

    view = GetActiveViewOrCreate("RenderView")
    view.ViewSize = [1400, 900]

    # The comb spans roughly x 100 to 145 um and y -50 to 50 um.
    comb_region = (85.0, 160.0, -55.0, 55.0)
    potential_png = os.path.join(args.output_dir, "comb_drive_potential.png")
    field_png = os.path.join(args.output_dir, "comb_drive_field.png")
    show_field(view, reader, "potential", potential_png, zoom_bounds=comb_region)
    show_field(view, magnitude, "electric_field_magnitude", field_png,
               zoom_bounds=comb_region)
    print("Wrote", potential_png)
    print("Wrote", field_png)


if __name__ == "__main__":
    main()
