#ifndef OMEGA_CFLNUMBEROPS_H
#define OMEGA_CFLNUMBEROPS_H

//===-- analysis/operators/CFLNumberOps.h - CFL number operators -*- C++
//-*-===//
//
/// \file
/// \brief Defines the analysis operators that compute advective CFL numbers
///
/// Three operators compute advective CFL (Courant) number fields from the
/// model state, using the full model time step:
///
/// - HorzCFLNumber, on edge layers: Dt |u| / dcEdge from NormalVelocity, the
///   same as MPAS-Ocean's CFLNumberGlobal.
/// - VertCFLNumber, on cell interfaces: Dt |w| / min(h(K-1), h(K)) from
///   TotalVerticalPseudoVelocity and the layer pseudo-thickness. It is zero at
///   the top and bottom interfaces, where w is zero.
/// - CFLNumber, on cell layers: the largest HorzCFLNumber over the edges of
///   the cell in that layer plus the larger VertCFLNumber of the layer's top
///   and bottom interfaces.
///
/// The pointwise formulas are in ocn/CFLNumber.h and are shared with the CFL
/// warnings in state validation. Inactive layers are zero.
///
/// Unlike other operators, these start a chain rather than transforming an
/// upstream Field named in it: "HorzCFLNumber_SpatialMax" is a valid chain,
/// so the names can be listed as Fields in GlobalStats. Analysis reads the
/// model Fields they depend on itself (see cflNumberOpInputs). CFLNumber
/// reads the output of the other two, which Analysis creates for it if no
/// other chain has. As with every operator, they are computed only when an
/// output that depends on them is due.
///
/// The operators always work on Real 2D arrays, so they are plain classes
/// rather than templates on the array type, and registerCFLNumberOps
/// registers them for the Real 2D keys only.
//
//===----------------------------------------------------------------------===//

#include "AnalysisOperator.h"

#include <string>
#include <vector>

namespace OMEGA {

/// Horizontal CFL number on edge layers, Dt |u| / dcEdge
class HorzCFLNumberOp : public AnalysisOperator {
 public:
   /// Name of the operator and of its output Field
   static constexpr const char *Name = "HorzCFLNumber";

   /// Creates the output Field. UpstreamNames holds the normal velocity Field
   /// name, as returned by cflNumberOpInputs.
   HorzCFLNumberOp(const std::vector<std::string>
                       &UpstreamNames, ///< [in] input field names
                   Config Options      ///< [in] operator config
   );

   /// Computes the CFL number on all local edges and active layers
   void compute(const TimeInstant &TimeStamp ///< [in] current timestamp
                ) override;

 private:
   Array2DReal OutputData; ///< CFL number (NEdgesSize, NVertLayers)
};

/// Vertical CFL number on cell interfaces, Dt |w| / min(h(K-1), h(K))
class VertCFLNumberOp : public AnalysisOperator {
 public:
   /// Name of the operator and of its output Field
   static constexpr const char *Name = "VertCFLNumber";

   /// Creates the output Field. UpstreamNames holds the total vertical
   /// pseudo-velocity and pseudo-thickness Field names, as returned by
   /// cflNumberOpInputs.
   VertCFLNumberOp(const std::vector<std::string>
                       &UpstreamNames, ///< [in] input field names
                   Config Options      ///< [in] operator config
   );

   /// Computes the CFL number on the interfaces of owned cells
   void compute(const TimeInstant &TimeStamp ///< [in] current timestamp
                ) override;

 private:
   Array2DReal OutputData; ///< CFL number (NCellsSize, NVertLayersP1)
};

/// Combined CFL number on cell layers: the largest horizontal CFL number over
/// the cell's edges plus the larger vertical CFL number of the layer's top
/// and bottom interfaces
class CFLNumberOp : public AnalysisOperator {
 public:
   /// Name of the operator and of its output Field
   static constexpr const char *Name = "CFLNumber";

   /// Creates the output Field. UpstreamNames holds the HorzCFLNumber and
   /// VertCFLNumber Field names, as returned by cflNumberOpInputs.
   CFLNumberOp(const std::vector<std::string>
                   &UpstreamNames, ///< [in] input field names
               Config Options      ///< [in] operator config
   );

   /// Computes the combined CFL number on the active layers of owned cells
   void compute(const TimeInstant &TimeStamp ///< [in] current timestamp
                ) override;

 private:
   Array2DReal OutputData; ///< CFL number (NCellsSize, NVertLayers)
};

/// Returns the names of the Fields that the CFL number operator OpName reads,
/// in the order its constructor expects, or an empty vector if OpName is not
/// a CFL number operator. Analysis uses this to build a chain that starts
/// with a CFL number. The model Field names come from the default OceanState
/// and VertAdv, which must exist.
std::vector<std::string>
cflNumberOpInputs(const std::string &OpName ///< [in] operator name
);

/// Registers the CFL number operators with the AnalysisOpFactory for the
/// Real 2D array keys
void registerCFLNumberOps();

} // end namespace OMEGA

#endif
