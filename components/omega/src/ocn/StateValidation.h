#ifndef OMEGA_STATEVALIDATION_H
#define OMEGA_STATEVALIDATION_H
//===-- ocn/StateValidation.h - ocean state validation ----------*- C++ -*-===//
//
/// \file
/// \brief Declares state validation functions for ocean state validation
///
/// Provides three functions:
///   - checkOceanState: checks for NaN and out-of-bounds conditions and
///     returns the NaN count and out-of-bounds count as a pair without
///     aborting. Suitable for testing.
///   - findMaxCFLNumbers: finds the largest horizontal and vertical advective
///     CFL numbers over the whole domain and where they occur.
///   - validateOceanState: calls checkOceanState and conditionally aborts
///     via MPI_Abort based on runtime YAML options AbortOnNan and AbortOnOOB
///     (under Omega::State::Validation). When both flags are false a
///     CRITICAL log message is emitted and the run continues. It also warns
///     when the largest horizontal or vertical CFL number exceeds
///     HorzCFLWarnThreshold or VertCFLWarnThreshold.
//
//===----------------------------------------------------------------------===//

#include "AuxiliaryState.h"
#include "HorzMesh.h"
#include "OceanState.h"
#include "TimeMgr.h"
#include "Tracers.h"
#include "VertAdv.h"
#include "VertCoord.h"

namespace OMEGA {

/// The largest value of a CFL number over the whole domain and where it
/// occurs. Every task gets the same values.
struct CFLMax {
   Real Value   = 0;  ///< largest CFL number, 0 if there are no active points
   I4 GlobalID  = -1; ///< 1-based global ID of its edge or cell, -1 if none
   I4 VertIndex = -1; ///< its layer (horizontal) or interface (vertical)
   Real LonOrX  = 0;  ///< its longitude (degrees) or, if planar, x (m)
   Real LatOrY  = 0;  ///< its latitude (degrees) or, if planar, y (m)
};

/// The largest horizontal and vertical CFL numbers
struct CFLMaxima {
   CFLMax Horz; ///< largest Dt |u| / dcEdge over owned edges and active layers
   CFLMax Vert; ///< largest Dt |w| / min(h(K-1), h(K)) over interior
                ///< interfaces of owned cells
};

/// Check ocean state fields for NaN values and out-of-bounds conditions
/// without aborting, returning counts of each error type found.
///
/// Only active ocean cells (where CellMask > 0) are checked. Critical log
/// messages are emitted for each type of error found.
///
/// The following fields are validated:
///   - PseudoThickness     : [1e-10, 1000]  (from OceanState)
///   - KineticEnergyCell   : [0, 10]
///                           (from AuxiliaryState::KineticAux)
///   - Temperature tracer  : [-10, 50]      (from Tracers)
///   - Salinity tracer     : [-2, 60]       (from Tracers)
///
/// \param[in] State       Ocean state to validate
/// \param[in] AuxState    Auxiliary state containing KineticEnergyCell
/// \param[in] VCoord      Vertical coordinate containing the CellMask
/// \param[in] TimeLevel   Time level index to validate (typically 0 = current)
/// \return std::pair<I4,I4> {NaN count, out-of-bounds count}; both 0 if valid
std::pair<I4, I4> checkOceanState(const OceanState *State,
                                  const AuxiliaryState *AuxState,
                                  const VertCoord *VCoord, I4 TimeLevel);

/// Find the largest horizontal and vertical advective CFL numbers over the
/// whole domain and where they occur, using the definitions in CFLNumber.h:
/// Dt |u| / dcEdge from the normal velocity on active edge layers, and
/// Dt |w| / min(h(K-1), h(K)) from the total vertical pseudo-velocity at the
/// interfaces between active layers. This is a collective call.
///
/// \param[in] State     Ocean state with the normal velocity and
///                       pseudo-thickness
/// \param[in] Mesh      Horizontal mesh
/// \param[in] VAdv      Vertical advection with the total vertical
///                       pseudo-velocity, already computed from State
/// \param[in] VCoord    Vertical coordinate with the masks and layer bounds
/// \param[in] TimeLevel Time level of State to use
/// \param[in] TimeStep  Model time step
/// \return the largest CFL numbers and their locations, on every task
CFLMaxima findMaxCFLNumbers(const OceanState *State, const HorzMesh *Mesh,
                            const VertAdv *VAdv, const VertCoord *VCoord,
                            I4 TimeLevel, const TimeInterval &TimeStep);

/// Check ocean state fields for NaN values and out-of-bounds conditions.
///
/// Calls checkOceanState and conditionally aborts via MPI_Abort based on the
/// runtime YAML options AbortOnNan and AbortOnOOB (under
/// Omega::State::Validation). Only active ocean cells (where CellMask > 0)
/// are checked.
///
/// The following fields are validated:
///   - PseudoThickness     : [1e-10, 1000]  (from OceanState)
///   - KineticEnergyCell   : [0, 10]
///                           (from AuxiliaryState::KineticAux)
///   - Temperature tracer  : [-10, 50]      (from Tracers)
///   - Salinity tracer     : [-2, 60]       (from Tracers)
///
/// If AbortOnNan is true and NaN values are detected, or AbortOnOOB is true
/// and out-of-bounds values are detected, a critical error is logged with a
/// stack backtrace and the run is aborted via MPI_Abort. When both flags are
/// false but errors are found, a CRITICAL log message is emitted and execution
/// continues.
///
/// It then finds the largest horizontal and vertical CFL numbers, as in
/// findMaxCFLNumbers with the default mesh and vertical advection, and logs a
/// warning with the value and its location for each that exceeds
/// HorzCFLWarnThreshold or VertCFLWarnThreshold (default 1, under
/// Omega::State::Validation). A threshold of zero or less turns its check
/// off.
///
/// \param[in] State       Ocean state to validate
/// \param[in] AuxState    Auxiliary state containing KineticEnergyCell
/// \param[in] VCoord      Vertical coordinate containing the CellMask
/// \param[in] TimeLevel   Time level index to validate (typically 0 = current)
/// \param[in] TimeStep    Model time step, for the CFL numbers
void validateOceanState(const OceanState *State, const AuxiliaryState *AuxState,
                        const VertCoord *VCoord, I4 TimeLevel,
                        const TimeInterval &TimeStep);

} // namespace OMEGA

//===----------------------------------------------------------------------===//
#endif // defined OMEGA_STATEVALIDATION_H
