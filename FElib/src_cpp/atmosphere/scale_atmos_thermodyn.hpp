/*
 * @par Description
 * The gas constant and the specific heats of the moist air (ATMOS_THERMODYN_specific_heat of the
 * SCALE library):
 *   Qdry = 1 - sum_q (q of the tracers with mass),  Xtot = Qdry Xdry + sum_q q X_q  (X = R, CV, CP).
 *
 * @author Yuta Kawai, Team SCALE
 */
#pragma once

#include <vector>

#include "data/scale_meshfield_base.hpp"

namespace FElib {
namespace atmosphere {

using Real = double;
using data::MeshField3D;

//! What a tracer contributes to the moist air (TRACER_MASS, _R, _CV, _CP). The default is a passive tracer.
struct TracerThermo {
    bool mass = false;                //!< a part of the total density
    Real R = 0.0, CV = 0.0, CP = 0.0;  //!< gas constant and specific heats [J/kg/K]

    //! Whether the moist air does not depend on the tracer.
    bool IsPassive() const { return !mass && R == 0.0 && CV == 0.0 && CP == 0.0; }
};

//! Calculates Qdry, Rtot, CVtot and CPtot from the mass ratios q of the tracers, on the device over the
//! interior. Without tracers that are not passive, the values are exactly those of the dry air.
//! @param thermo one for each field of q.
//! @throws std::invalid_argument if the numbers of q and thermo differ, or the fields are not
//!         kNodesVal fields on one mesh.
void CalcSpecificHeat(MeshField3D& Qdry, MeshField3D& Rtot, MeshField3D& CVtot, MeshField3D& CPtot,
                      const std::vector<const MeshField3D*>& q, const std::vector<TracerThermo>& thermo);

}  // namespace atmosphere
}  // namespace FElib
