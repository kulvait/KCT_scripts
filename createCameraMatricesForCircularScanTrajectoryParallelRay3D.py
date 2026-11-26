#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Script to create camera matrices related to the circular scan in Parallel ray geometry
See also
https://kulvait.github.io/KCT_doc/posts/working-with-kct-cbct-5-parallel-beam-geometry.html

The matrices are computed by pykct.PB2D.projection_matrix2D, see its docstring
for the geometry and conventions.

Units of lenghth are by convention millimeters

@author: Vojtěch Kulvait
@license: GNU GPL3
@date: 2021-2026

"""

import argparse
import numpy as np
import scipy.io
import json
import os
import sys
from denpy import DEN
from pykct.PB2D import projection_matrix2D

#Defaults will be taken from https://confluence.desy.de/display/P5I/Detectors, KIT CMOS, no magnification
parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
parser.add_argument("outputMatrixFile")
parser.add_argument("--projection-sizex", type=int, default=5120, help="PX dimension of detector in pixel count, defaults to 5120.")
parser.add_argument("--projection-sizey", type=int, default=3840, help="PY dimension of detector in pixel count, defaults to 3840.")
parser.add_argument("--pixel-sizex", type=float, default=0.064, help="X pixel size, defaults to 0.0064.")
parser.add_argument("--pixel-sizey", type=float, default=0.064, help="Y pixel size, defaults to 0.0064.")
parser.add_argument("--detector-centerx", type=float, default=0., help="Coordinate x of the center of the detector, defaults to 0.0.")
parser.add_argument("--detector-centery", type=float, default=0., help="Coordinate y of the center of the detector, defaults to 0.0.")
parser.add_argument("--detector-centerz", type=float, default=0., help="Coordinate z of the center of the detector, defaults to 0.0.")
parser.add_argument("--detector-center-offsetvx", type=float, default=0., help="Offset of the center of the detector, detector_center_offsetvx * VX + detector_center_offsetvy * VY is added to the coordinates of the center of the detector for each angle, defaults to 0.0.")
parser.add_argument("--detector-center-offsetvy", type=float, default=0., help="Offset of the center of the detector, detector_center_offsetvx * VX + detector_center_offsetvy * VY is added to the coordinates of the center of the detector for each angle, defaults to 0.0.")
parser.add_argument("--number-of-angles", type=int, default=5001, help="Number of views of the circular trajectory, .")
parser.add_argument("--theta-zero", type=float, default=0, help="Initial angle theta from Radon transform in degrees, defaults to zero. See also https://kulvait.github.io/KCT_doc/posts/tomographic-notes-1-geometric-conventions.html")
parser.add_argument("--theta-angular-range", type=float, default=360, help="This is angular range in degrees, along which possitions are distributed.")
parser.add_argument("--endpoint", action="store_true", default=False, help="If specified include thetaZero+thetaAngularRange as a endpoint of the discretization, if not specified the end point is not included by default as it often coincide with start point.")
parser.add_argument("--material-ct-convention", action="store_true", default=False, help="The z axis direction and PY direction will coincide, that is usually not the case in medical CT praxis. See also https://kulvait.github.io/KCT_doc/posts/tomographic-notes-1-geometric-conventions.html.")
parser.add_argument("--petra-compatibility-transform", action="store_true", help="Make geometry compatible with that used by JM in his reconstruction scripts")
parser.add_argument("--angles-mat", type=str, default=None, help="Sequence of angles stored in mat file.")
parser.add_argument("--force", action="store_true")
parser.add_argument("--write-params-file", action="store_true")
parser.add_argument('--_json-message', default="Created using KCT script createCameraMatricesForCircularScanTrajectoryParallelRay3D.py", help=argparse.SUPPRESS)
ARG = parser.parse_args()

def checkFileExistence(f):
	if os.path.exists(f):
		if os.path.isfile(f):
			if ARG.force:
				os.remove(f)
				return
			else:
				print("File %s exist, add --force to proceed."%f)
				sys.exit(1)
		else:
			print("Path %s exist remove to proceed."%f)
			sys.exit(1)

def degToRad(angle):
	return np.pi*angle/180

#PETRA compatibility transform
def JTransform(angle):
	return -angle - 0.5*np.pi

checkFileExistence(ARG.outputMatrixFile)
paramsFile="%s.params"%ARG.outputMatrixFile
if ARG.write_params_file:
	checkFileExistence(paramsFile)

if ARG.angles_mat is not None:
	matlab_dic = scipy.io.loadmat(ARG.angles_mat)
	directionAngles = np.ravel(matlab_dic["angles"])
else:
	VIEWCOUNT = ARG.number_of_angles
	THETA = degToRad(ARG.theta_zero)
	RANGE = degToRad(ARG.theta_angular_range)
	#Let's create specified set of projection matrices as np.array
	directionAngles = np.linspace(THETA, THETA + RANGE, num=VIEWCOUNT, endpoint=ARG.endpoint)

if ARG.petra_compatibility_transform:
	directionAngles = [JTransform(x) for x in directionAngles]

CameraMatrices = np.array([
	projection_matrix2D(float(theta),
	                    ARG.projection_sizex, ARG.projection_sizey,
	                    ARG.pixel_sizex, ARG.pixel_sizey,
	                    detector_centerx=ARG.detector_centerx,
	                    detector_centery=ARG.detector_centery,
	                    detector_centerz=ARG.detector_centerz,
	                    detector_center_offsetvx=ARG.detector_center_offsetvx,
	                    detector_center_offsetvy=ARG.detector_center_offsetvy,
	                    material_ct_convention=ARG.material_ct_convention)
	for theta in directionAngles], dtype=np.float64).reshape((-1, 2, 4))

DEN.storeNdarrayAsDEN(ARG.outputMatrixFile, CameraMatrices, force=ARG.force)
#Solution from https://stackoverflow.com/a/55114771
if ARG.write_params_file:
	with open(paramsFile, 'w') as f:
		json.dump(ARG.__dict__, f, indent=2, sort_keys=True)
