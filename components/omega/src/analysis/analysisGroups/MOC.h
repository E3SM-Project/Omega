#ifndef OMEGA_MOC_H
#define OMEGA_MOC_H
//===-- analysis/analysisGroups/MOC.h - Line-based MOC ----------*- C++ -*-===//
/// \file
/// \brief Latitude-line overturning sampled at shared fixed elevations.
///
/// \ConfigInput
/// Lines: named families with latitude bounds/spacing and longitude windows.
/// ElevationSpacing, SpacingBreakDepths: piecewise depth spacing in metres.
/// UseReferenceInterfaces: freeze initial mean geometric interfaces instead.
/// \EndConfigInput
#include "Analysis.h"
#include "AnalysisGroup.h"
#include "Config.h"

namespace OMEGA {
class MOC : public AnalysisGroup {
 public:
   MOC(const std::string &Name, Config &Options, Analysis *Manager);
   /// Populates a frozen grid from the initial mean geometric interfaces, or
   /// validates its restoration after a restart. Registered with
   /// Analysis::addStateInitTask; never recomputes on restart.
   static void initializeReferenceElevations(
       const std::string &GridName, ///< [in] elevation grid field name
       bool ReadRestart             ///< [in] grid was read from restart
   );
};
} // namespace OMEGA
#endif
