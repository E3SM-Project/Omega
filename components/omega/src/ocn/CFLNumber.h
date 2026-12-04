#ifndef OMEGA_CFLNUMBER_H
#define OMEGA_CFLNUMBER_H
//===-- ocn/CFLNumber.h - advective CFL numbers -----------------*- C++ -*-===//
//
/// \file
/// \brief Pointwise advective CFL (Courant) numbers
///
/// The horizontal CFL number on an edge layer is Dt |u| / dcEdge, the same as
/// MPAS-Ocean's CFLNumberGlobal. The vertical CFL number at the interface
/// between layers K-1 and K is Dt |w| / min(h(K-1), h(K)), where w is the
/// total vertical pseudo-velocity through the interface and h the layer
/// pseudo-thickness, so the thinner of the two layers it separates sets the
/// limit. Dt is the full model time step.
///
/// These functions are shared by the CFL number analysis operators and the
/// CFL warnings in state validation, so the two use the same definitions.
//
//===----------------------------------------------------------------------===//

#include "DataTypes.h"
#include "OmegaKokkos.h"

namespace OMEGA {

/// Horizontal CFL number, Dt |u| / dcEdge, for one edge layer
KOKKOS_INLINE_FUNCTION Real horzCFLNumber(const Real NormalVelocity,
                                          const Real DcEdge, const Real Dt) {
   return Dt * Kokkos::fabs(NormalVelocity) / DcEdge;
}

/// Vertical CFL number, Dt |w| / min(h(K-1), h(K)), for the interface between
/// two active layers
KOKKOS_INLINE_FUNCTION Real vertCFLNumber(const Real VertPseudoVelocity,
                                          const Real PseudoThickAbove,
                                          const Real PseudoThickBelow,
                                          const Real Dt) {
   return Dt * Kokkos::fabs(VertPseudoVelocity) /
          Kokkos::min(PseudoThickAbove, PseudoThickBelow);
}

} // namespace OMEGA

//===----------------------------------------------------------------------===//
#endif // defined OMEGA_CFLNUMBER_H
