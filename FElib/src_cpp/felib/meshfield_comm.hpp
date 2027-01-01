/*
 * @par Description
 * The halo exchange of the fields on the meshes of FElib (an umbrella header):
 * the communicators for the 1D, 2D (rectangular) and 3D (cubic) domains, and for
 * the 2D and 3D cubed-sphere domains.
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include "data/scale_meshfieldcomm_1d.hpp"
#include "data/scale_meshfieldcomm_rectdom2d.hpp"
#include "data/scale_meshfieldcomm_cubedom3d.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom2d.hpp"
#include "data/scale_meshfieldcomm_cubedspheredom3d.hpp"
