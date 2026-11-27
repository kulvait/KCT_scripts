#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Create projection matrices of a circular scan in the parallel ray geometry.

Self contained version of the pykct script
pykct/scripts/createCameraMatricesForCircularScanTrajectoryPB.py, created based
on pykct commit b5305de. It has the same command line interface, but instead
of importing pykct.PB2D, the functions creating the matrices are copied into
this file so that it can be studied how the matrices are created. The only
dependencies are numpy, denpy and, for --angles-mat, scipy. When changing the
geometry, change pykct.PB2D first, it is the reference implementation.

Two subcommands produce the two matrix formats of KCT:

    PB3D  2x4 matrices [[a, px0], [b, py0]] of the 3D parallel beam tools
          kct-pb-*, computed by projection_matrix2D.
    PB2D  1x4 matrices [[a0, a1, a2, a3]] of the 2D parallel beam tools
          kct-pb2d-*, computed by projection_matrix1D.

The angles are either a uniform discretization of the circular scan
(--number-of-angles, --theta-zero, --theta-angular-range, --endpoint), an
explicit list --angles in degrees or a mat file --angles-mat in radians.

Theory and conventions, see
https://kulvait.github.io/KCT_doc/posts/working-with-kct-cbct-5-parallel-beam-geometry.html
(general parallel beam model, non orthogonal detector axes, Gram matrix)
https://kulvait.github.io/KCT_doc/posts/working-with-kct-cbct-6-parallel-beam-geometry-2d.html
(orthogonal detector, 2D -> 1D matrices of kct-pb2d-*, skewed rotation axis)
https://kulvait.github.io/KCT_doc/posts/tomographic-notes-1-geometric-conventions.html
(angle theta, material and medical CT conventions)

Units of length are by convention millimeters.

Usage:
    createCameraMatricesForCircularScanTrajectoryPB.py PB3D CM.den --number-of-angles 1800 --theta-angular-range 180
    createCameraMatricesForCircularScanTrajectoryPB.py PB2D CM.den --projection-sizex 2560 --angles 0,45,90.5
    createCameraMatricesForCircularScanTrajectoryPB.py PB2D CM.den --angles=-20,0,20

@author: Vojtěch Kulvait
@license: GNU GPL3
@date: 2021-2026
"""

import argparse
import json
import os
import re
import sys

import numpy as np
from denpy import DEN

# Defaults of the uniform discretization, the options default to None to detect their explicit use
NUMBER_OF_ANGLES = 5001
THETA_ZERO = 0.0
THETA_ANGULAR_RANGE = 360.0

# ---------------------------------------------------------------------------
# Matrices, copied from pykct.PB2D (pykct commit b5305de)
# ---------------------------------------------------------------------------


def projection_matrix2D(theta,
                        detector_sizex,
                        detector_sizey,
                        pixel_sizex,
                        pixel_sizey,
                        detector_centerx=0.0,
                        detector_centery=0.0,
                        detector_centerz=0.0,
                        detector_center_offsetvx=0.0,
                        detector_center_offsetvy=0.0,
                        rotation_center_offset_pix=0.0,
                        material_ct_convention=True):
    """
    Projection matrix of a single view of the parallel ray geometry, 2x4 format.

    The matrix maps a point x = (x, y, z) of the volume to the detector
    coordinates (PX, PY), measured in pixels,

        PX = a . x + px0
        PY = b . x + py0,

    and it is returned as the 2x4 array [[a, px0], [b, py0]]. The detector
    coordinate k is the center of the pixel with index k, so that the pixel k
    covers [k - 0.5, k + 0.5] and the geometric center of a detector with
    N = detector_sizex columns and M = detector_sizey rows is at
    ((N - 1) / 2, (M - 1) / 2).

    Geometry
    --------
    The rotation axis is the z axis and theta is the angle of the Radon
    transform, measured counterclockwise from the x axis. DX and DY are the
    unit vectors along increasing PX and PY,

        material CT convention (default):   DX = (cos theta,  sin theta, 0)
                                            DY = (0, 0,  1)
        medical CT convention:              DX = (cos theta, -sin theta, 0)
                                            DY = (0, 0, -1)

    In the material convention the detector rows PY grow with z. The medical
    convention mirrors z so that the rows grow towards -z, and since
    mirroring one axis reverses the orientation, the detector rotates by
    -theta in the xy plane. Rays are orthogonal to both DX and DY, so the
    rows of the matrix are

        a = DX / pixel_sizex,    b = DY / pixel_sizey.

    A row of a parallel ray projection matrix only fixes the direction of
    the detector, the position along the rays does not change the projection.
    For non orthogonal detector axes the rows are the dual basis of the
    detector vectors computed by means of the Gram matrix, see KCT_doc post
    working-with-kct-cbct-5 and pykct.PB2D.projection_matrix2D_vectors.

    Detector position
    -----------------
    The detector center C is

        C = (detector_centerx, detector_centery, detector_centerz)
            + detector_center_offsetvx * DX + detector_center_offsetvy * DY,

    the offsets thus move the center along the detector directions by a
    physical length, independent of theta. C is imaged at the center of the
    detector shifted by rotation_center_offset_pix pixels in PX,

        px0 = (N - 1) / 2 - a . C + rotation_center_offset_pix
        py0 = (M - 1) / 2 - b . C.

    With the default C = 0 the rotation axis (x = y = 0) is imaged at
    the column

        PX = (N - 1) / 2 + rotation_center_offset_pix
             - detector_center_offsetvx / pixel_sizex,

    positive rotation_center_offset_pix moves the image of the rotation axis
    towards higher column indices, which is the convention of
    --rotation-center-offset-pix of createProjectionMatrices.py and of the
    rotation center detection scripts.

    The detector axes DX and DY are orthogonal and the rotation axis is
    parallel to DY, so the matrix has no skew, a[2] = 0. For a skewed
    rotation axis use the 1x4 format of projection_matrix1D.

    Parameters
    ----------
    theta : float
        Angle of the Radon transform in radians.
    detector_sizex : int
        N, number of detector pixels in x (columns).
    detector_sizey : int
        M, number of detector pixels in y (rows).
    pixel_sizex : float
        Pixel size in x.
    pixel_sizey : float
        Pixel size in y.
    detector_centerx, detector_centery, detector_centerz : float
        Coordinates of the center of the detector before the offsets.
    detector_center_offsetvx, detector_center_offsetvy : float
        Offsets of the center of the detector along DX and DY in units of
        length, see above.
    rotation_center_offset_pix : float
        Shift of the image of the rotation axis in pixels, see above.
    material_ct_convention : bool
        If True (default), PY grows with z, otherwise the medical convention
        is used.

    Returns
    -------
    numpy.ndarray
        Array of shape (2, 4) and dtype float64, [[a, px0], [b, py0]].
    """
    N = float(detector_sizex)
    M = float(detector_sizey)
    # Unit direction vectors along increasing PX and PY coordinates
    if material_ct_convention:
        DX = np.array([np.cos(theta), np.sin(theta), 0.0], dtype=np.float64)
        DY = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    else:
        DX = np.array([np.cos(theta), -np.sin(theta), 0.0], dtype=np.float64)
        DY = np.array([0.0, 0.0, -1.0], dtype=np.float64)
    a = DX / pixel_sizex
    b = DY / pixel_sizey
    detectorCenter = np.array([detector_centerx, detector_centery, detector_centerz], dtype=np.float64) \
        + DX * detector_center_offsetvx + DY * detector_center_offsetvy
    px0 = N * 0.5 - 0.5 - detectorCenter.dot(a) + rotation_center_offset_pix
    py0 = M * 0.5 - 0.5 - detectorCenter.dot(b)
    return np.array([np.append(a, px0), np.append(b, py0)], dtype=np.float64)


def projection_matrix1D(theta,
                        detector_size,
                        pixel_size,
                        detector_centerx=0.0,
                        detector_centery=0.0,
                        detector_center_offsetvx=0.0,
                        rotation_center_offset_pix=0.0,
                        rotation_center_slope=0.0,
                        material_ct_convention=True):
    """
    Projection matrix of a single view of the parallel ray geometry, 1x4 format
    of the kct-pb2d-* tools.

    The geometry in the xy plane and the parameters are those of
    projection_matrix2D, the matrix is its first row [a0, a1, a2, a3] with a2
    replaced by rotation_center_slope. The third coordinate is not the
    coordinate z but the detector row index r, the matrix maps the point
    (x, y) of the slice imaged by the row r to the detector column

        PX = a0 * x + a1 * y + a2 * r + a3,
        a2 = rotation_center_slope.

    So the rotation axis is imaged in the row r at the column

        PX = (N - 1) / 2 + rotation_center_offset_pix
             + rotation_center_slope * r - detector_center_offsetvx / pixel_size,

    where N = detector_size. The skew is thus not a property of the volume
    geometry, it is a protocol between the caller and the kct-pb2d-* tools,
    which evaluate the matrix at r = --z-level2d-origin + row index of the
    processed projections, e.g. with --slab-from. A linear fit
    offset(r) = A + B * r of the rotation center in pixels is encoded by
    rotation_center_offset_pix = A and rotation_center_slope = B, and
    --z-level2d-origin is the row of the first processed projection row in
    the row coordinates of the fit, 0 if they are the same. Without skew,
    the matrix is the first row of projection_matrix2D and r is irrelevant.

    Parameters
    ----------
    theta : float
        Angle of the Radon transform in radians.
    detector_size : int
        N, number of detector pixels in x (columns).
    pixel_size : float
        Pixel size in x.
    detector_centerx, detector_centery : float
        Coordinates of the center of the detector before the offset.
    detector_center_offsetvx : float
        Offset of the center of the detector along DX in units of length.
    rotation_center_offset_pix : float
        Shift of the image of the rotation axis in pixels in the row r = 0.
    rotation_center_slope : float
        Shift of the image of the rotation axis in pixels per detector row r.
    material_ct_convention : bool
        If True (default), the detector rotates by theta, otherwise by -theta
        in the xy plane, see projection_matrix2D.

    Returns
    -------
    numpy.ndarray
        Array of shape (1, 4) and dtype float64, [[a0, a1, a2, a3]].
    """
    pm2d = projection_matrix2D(theta, detector_size, 1, pixel_size, 1.0,
                               detector_centerx=detector_centerx,
                               detector_centery=detector_centery,
                               detector_center_offsetvx=detector_center_offsetvx,
                               rotation_center_offset_pix=rotation_center_offset_pix,
                               material_ct_convention=material_ct_convention)
    pm1d = pm2d[0].copy()
    # Third coordinate is the detector row index, PX changes by rotation_center_slope per row
    pm1d[2] = rotation_center_slope
    return pm1d.reshape((1, 4))


# ---------------------------------------------------------------------------
# Script, same as pykct/scripts/createCameraMatricesForCircularScanTrajectoryPB.py
# ---------------------------------------------------------------------------


def check_output(path, force):
    """Exit with an error if path exists and force is not set."""
    if os.path.exists(path) and not force:
        print(f"Error: File '{path}' already exists.")
        print("Use --force to overwrite.")
        sys.exit(1)


def petra_compatibility_transform(theta):
    """
    Map the rotation angle of a PETRA dataset to the angle theta of the Radon
    transform, so that the geometry matches the convention of the PETRA
    reconstruction scripts https://github.com/moosmann/matlab.
    """
    return -theta - 0.5 * np.pi


def parse_angles(s):
    """
    Parse the list of angles in degrees separated by commas and/or whitespace,
    e.g. "20,60.001,180" or "20 60.001 180".
    """
    tokens = [t for t in re.split(r"[,\s]+", s.strip()) if t != ""]
    if len(tokens) == 0:
        raise argparse.ArgumentTypeError("empty list of angles")
    try:
        return np.array([float(t) for t in tokens], dtype=np.float64)
    except ValueError as e:
        raise argparse.ArgumentTypeError("invalid list of angles %r: %s" % (s, e))


def common_arguments():
    """Options shared by both subcommands, the subcommand specific ones are added in main."""
    p = argparse.ArgumentParser(add_help=False)
    p.add_argument("outputMatrixFile", help="Output DEN file of FLOAT64 projection matrices.")
    # Defaults from https://confluence.desy.de/display/P5I/Detectors, KIT CMOS, no magnification
    p.add_argument("--projection-sizex", type=int, default=5120, help="PX dimension of detector in pixel count.")
    p.add_argument("--pixel-sizex", type=float, default=0.064, help="X pixel size.")
    p.add_argument("--detector-centerx", type=float, default=0., help="Coordinate x of the center of the detector.")
    p.add_argument("--detector-centery", type=float, default=0., help="Coordinate y of the center of the detector.")
    p.add_argument("--detector-center-offsetvx", type=float, default=0., help="Offset of the center of the detector along VX/|VX| in units of length, added to the center of the detector for each angle.")
    p.add_argument("--rotation-center-offset-pix", type=float, default=0., help="Shift of the image of the rotation axis in pixels, positive towards higher PX, the rotation axis is imaged at (projection_sizex-1)/2 + ROTATION_CENTER_OFFSET_PIX - detector_center_offsetvx/pixel_sizex.")
    p.add_argument("--material-ct-convention", action="store_true", default=False, help="The z axis direction and PY direction will coincide, that is usually not the case in medical CT praxis. See also https://kulvait.github.io/KCT_doc/posts/tomographic-notes-1-geometric-conventions.html.")
    a = p.add_argument_group("angles", "Uniform discretization of the circular scan by default, or explicit angles by --angles or --angles-mat.")
    a.add_argument("--number-of-angles", type=int, default=None, help="Number of views of the circular trajectory. [default %d]" % NUMBER_OF_ANGLES)
    a.add_argument("--theta-zero", type=float, default=None, help="Initial angle theta from Radon transform in degrees. See also https://kulvait.github.io/KCT_doc/posts/tomographic-notes-1-geometric-conventions.html [default %g]" % THETA_ZERO)
    a.add_argument("--theta-angular-range", type=float, default=None, help="Angular range in degrees along which positions are distributed. [default %g]" % THETA_ANGULAR_RANGE)
    a.add_argument("--endpoint", action="store_true", default=False, help="Include thetaZero+thetaAngularRange as an endpoint of the discretization, by default it is not included as it often coincides with the start point.")
    a.add_argument("--angles", type=parse_angles, default=None, metavar="LIST", help="Explicit angles theta in degrees separated by commas, e.g. --angles 20,60.001,180. Use --angles=-20,0,20 when the first angle is negative.")
    a.add_argument("--angles-mat", type=str, default=None, help="Sequence of angles in radians stored as variable angles in a mat file.")
    a.add_argument("--petra-compatibility-transform", action="store_true", help="Interpret the angles as rotation angles of a PETRA dataset and transform them by theta = -angle - pi/2, so that the geometry matches the convention of https://github.com/moosmann/matlab.")
    p.add_argument("--force", action="store_true", help="Overwrite existing output files.")
    p.add_argument("--write-params-file", action="store_true", help="Write parameters of the call to OUTPUTMATRIXFILE.params.")
    p.add_argument('--_json-message', default="Created using self contained script createCameraMatricesForCircularScanTrajectoryPB.py based on pykct b5305de", help=argparse.SUPPRESS)
    return p


def direction_angles(parser, ARG):
    """Angles theta in radians, after the optional PETRA transform."""
    uniformSpecified = ARG.number_of_angles is not None or ARG.theta_zero is not None \
        or ARG.theta_angular_range is not None or ARG.endpoint
    explicit = [o for o, v in (("--angles", ARG.angles), ("--angles-mat", ARG.angles_mat)) if v is not None]
    if len(explicit) > 1:
        parser.error("--angles and --angles-mat are mutually exclusive")
    if len(explicit) == 1 and uniformSpecified:
        parser.error("%s can not be combined with --number-of-angles, --theta-zero, --theta-angular-range or --endpoint" % explicit[0])
    if ARG.angles is not None:
        theta = np.deg2rad(ARG.angles)
    elif ARG.angles_mat is not None:
        import scipy.io
        theta = np.ravel(scipy.io.loadmat(ARG.angles_mat)["angles"]).astype(np.float64)
    else:
        count = NUMBER_OF_ANGLES if ARG.number_of_angles is None else ARG.number_of_angles
        if count < 1:
            parser.error("--number-of-angles must be positive")
        start = np.deg2rad(THETA_ZERO if ARG.theta_zero is None else ARG.theta_zero)
        span = np.deg2rad(THETA_ANGULAR_RANGE if ARG.theta_angular_range is None else ARG.theta_angular_range)
        theta = np.linspace(start, start + span, num=count, endpoint=ARG.endpoint)
    if ARG.petra_compatibility_transform:
        theta = petra_compatibility_transform(theta)
    return theta


def matrices_PB3D(theta, ARG):
    return np.array([
        projection_matrix2D(float(t), ARG.projection_sizex, ARG.projection_sizey,
                            ARG.pixel_sizex, ARG.pixel_sizey,
                            detector_centerx=ARG.detector_centerx,
                            detector_centery=ARG.detector_centery,
                            detector_centerz=ARG.detector_centerz,
                            detector_center_offsetvx=ARG.detector_center_offsetvx,
                            detector_center_offsetvy=ARG.detector_center_offsetvy,
                            rotation_center_offset_pix=ARG.rotation_center_offset_pix,
                            material_ct_convention=ARG.material_ct_convention) for t in theta
    ], dtype=np.float64).reshape((-1, 2, 4))


def matrices_PB2D(theta, ARG):
    return np.array([
        projection_matrix1D(float(t), ARG.projection_sizex, ARG.pixel_sizex,
                            detector_centerx=ARG.detector_centerx,
                            detector_centery=ARG.detector_centery,
                            detector_center_offsetvx=ARG.detector_center_offsetvx,
                            rotation_center_offset_pix=ARG.rotation_center_offset_pix,
                            rotation_center_slope=ARG.rotation_center_slope,
                            material_ct_convention=ARG.material_ct_convention) for t in theta
    ], dtype=np.float64).reshape((-1, 1, 4))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0].strip(),
                                     formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    sub = parser.add_subparsers(dest="format", required=True, metavar="{PB3D,PB2D}")
    common = common_arguments()

    p3 = sub.add_parser("PB3D", parents=[common], formatter_class=argparse.ArgumentDefaultsHelpFormatter,
                        help="2x4 matrices [[a, px0], [b, py0]] of the 3D parallel beam tools kct-pb-*.",
                        description="2x4 matrices [[a, px0], [b, py0]] mapping (x, y, z) to (PX, PY), see projection_matrix2D.")
    p3.add_argument("--projection-sizey", type=int, default=3840, help="PY dimension of detector in pixel count.")
    p3.add_argument("--pixel-sizey", type=float, default=0.064, help="Y pixel size.")
    p3.add_argument("--detector-centerz", type=float, default=0., help="Coordinate z of the center of the detector.")
    p3.add_argument("--detector-center-offsetvy", type=float, default=0., help="Offset of the center of the detector along VY/|VY| in units of length, added to the center of the detector for each angle.")
    p3.set_defaults(create=matrices_PB3D, rows=2)

    p2 = sub.add_parser("PB2D", parents=[common], formatter_class=argparse.ArgumentDefaultsHelpFormatter,
                        help="1x4 matrices [[a0, a1, a2, a3]] of the 2D parallel beam tools kct-pb2d-*.",
                        description="1x4 matrices [[a0, a1, a2, a3]] mapping (x, y, r) to PX = a0*x + a1*y + a2*r + a3, where r is the detector row index, see projection_matrix1D. The kct-pb2d-* tools evaluate r = --z-level2d-origin + row index of the processed projections.")
    p2.add_argument("--rotation-center-slope", type=float, default=0., help="Shift of the image of the rotation axis in pixels per detector row r, a2 of the matrix. ROTATION_CENTER_OFFSET_PIX is then the shift in the row r = 0.")
    p2.set_defaults(create=matrices_PB2D, rows=1)

    ARG = parser.parse_args(argv)
    activeParser = p3 if ARG.format == "PB3D" else p2
    theta = direction_angles(activeParser, ARG)

    check_output(ARG.outputMatrixFile, ARG.force)
    paramsFile = "%s.params" % ARG.outputMatrixFile
    if ARG.write_params_file:
        check_output(paramsFile, ARG.force)

    CameraMatrices = ARG.create(theta, ARG)
    DEN.storeNdarrayAsDEN(ARG.outputMatrixFile, CameraMatrices, force=ARG.force)
    if ARG.write_params_file:
        params = {k: v for k, v in vars(ARG).items() if k not in ("create", "rows")}
        if params.get("angles") is not None:
            params["angles"] = [float(x) for x in params["angles"]]
        with open(paramsFile, 'w') as f:
            json.dump(params, f, indent=2, sort_keys=True)


if __name__ == "__main__":
    sys.exit(main())
