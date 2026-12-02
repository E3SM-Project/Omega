#ifndef OMEGA_SURFACE_FLUX_H
#define OMEGA_SURFACE_FLUX_H
//===-- ocn/SurfaceFlux.h - Surface Flux Helpers ----------*- C++ -*-===//
//
/// \file
/// \brief Shared surface heat and freshwater flux calculations
//
//===----------------------------------------------------------------------===//

#include "Eos.h"
#include "GlobalConstants.h"
#include "MathUtils.h"

namespace OMEGA {

/// Enthalpy (W/m^2) of the sea-ice meltwater included in SeaIceHeatFlux,
/// taken at the freezing CT of the meltwater (sea-ice salinity when known,
/// otherwise the top-layer salinity). PTop is the sea pressure [Pa] in the
/// top layer.
KOKKOS_INLINE_FUNCTION Real
sfcSeaIceLiqEnthalpy(I4 ICell, Real SaTop, Real PTop, EosType EosChoice,
                     const Array1DReal &SeaIceFreshWaterFlux,
                     const Array1DReal &SeaIceSaltFlux) {
   const Real SeaIceFreshWater = SeaIceFreshWaterFlux(ICell);
   const Real SeaIceSalt       = SeaIceSaltFlux(ICell);
   const Real SaSeaIce = SeaIceFreshWater > 0.0_Real && SeaIceSalt > 0.0_Real
                             ? SeaIceSalt / SeaIceFreshWater * Salt2PPt
                             : SaTop;
   return SeaIceFreshWater * Cp0Sw *
          Eos::calcCtFreezing(EosChoice, SaSeaIce, PTop, 0.0_Real);
}

/// Surface heat flux used by KPP buoyancy forcing, excluding mass-flux
/// enthalpy carried by the tracer tendency. PTop is the sea pressure [Pa]
/// in the top layer.
KOKKOS_INLINE_FUNCTION Real sfcHeatFluxWithoutMassEnthalpy(
    I4 ICell, Real SaTop, Real PTop, EosType EosChoice,
    const Array1DReal &LongWaveHeatFluxUp,
    const Array1DReal &LongWaveHeatFluxDown,
    const Array1DReal &ShortWaveHeatFlux, const Array1DReal &SensibleHeatFlux,
    const Array1DReal &SeaIceHeatFlux, const Array1DReal &SeaIceFreshWaterFlux,
    const Array1DReal &SeaIceSaltFlux, const Array1DReal &LatentHeatFluxEvap,
    const Array1DReal &SnowFlux, const Array1DReal &IceRunoffFlux) {

   const Real SeaIceLiqEnthalpyEstimate = sfcSeaIceLiqEnthalpy(
       ICell, SaTop, PTop, EosChoice, SeaIceFreshWaterFlux, SeaIceSaltFlux);

   return LongWaveHeatFluxUp(ICell) + LongWaveHeatFluxDown(ICell) +
          ShortWaveHeatFlux(ICell) + SensibleHeatFlux(ICell) +
          SeaIceHeatFlux(ICell) - SeaIceLiqEnthalpyEstimate +
          LatentHeatFluxEvap(ICell) +
          (SnowFlux(ICell) + IceRunoffFlux(ICell)) * -LatIce;
}

/// Net surface freshwater mass flux (kg/m^2/s) entering the top layer.
/// RiverRunoffFrac is the fraction of river runoff that enters the top layer
/// (see RiverRunoffProfile); it is exactly 1 when runoff is not spread.
KOKKOS_INLINE_FUNCTION Real sfcFreshWaterFlux(
    I4 ICell, const Array1DReal &SnowFlux, const Array1DReal &RainFlux,
    const Array1DReal &EvaporationFlux, const Array1DReal &SeaIceFreshWaterFlux,
    const Array1DReal &IceRunoffFlux, const Array1DReal &RiverRunoffFlux,
    Real RiverRunoffFrac) {
   return SnowFlux(ICell) + RainFlux(ICell) + EvaporationFlux(ICell) +
          SeaIceFreshWaterFlux(ICell) + IceRunoffFlux(ICell) +
          RiverRunoffFlux(ICell) * RiverRunoffFrac;
}

/// Vertical profile over which river runoff enters the ocean. When enabled,
/// the runoff passing down through an interface decays exponentially with
/// its depth below the top of the column, as in MPAS-Ocean, and whatever
/// would pass below the deepest active layer is put in that layer. When
/// disabled, all river runoff enters the top active layer.
struct RiverRunoffProfile {
   bool Enabled          = false;
   Real AttenuationDepth = 10.0_Real; ///< e-folding depth [m]

   /// Fraction of a cell's river runoff passing down through the top
   /// interface of layer K, given the top (KTop) and bottom (KBot) active
   /// layers of the cell
   KOKKOS_INLINE_FUNCTION Real
   transmission(I4 ICell, I4 K, I4 KTop, I4 KBot,
                const Array2DReal &GeomZInterface) const {
      if (K <= KTop)
         return 1.0_Real;
      if (!Enabled || K > KBot)
         return 0.0_Real;
      const Real Depth = GeomZInterface(ICell, KTop) - GeomZInterface(ICell, K);
      return Math::exp(Math::max(-Depth / AttenuationDepth, -100.0_Real));
   }

   /// Fraction of a cell's river runoff deposited in layer K; the fractions
   /// over the active layers sum to 1
   KOKKOS_INLINE_FUNCTION Real
   fraction(I4 ICell, I4 K, I4 KTop, I4 KBot,
            const Array2DReal &GeomZInterface) const {
      return transmission(ICell, K, KTop, KBot, GeomZInterface) -
             transmission(ICell, K + 1, KTop, KBot, GeomZInterface);
   }
};

} // namespace OMEGA

#endif // OMEGA_SURFACE_FLUX_H
