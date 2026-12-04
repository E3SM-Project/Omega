//===-- analysis/operators/CFLNumberOps.cpp - CFL number ops ----*- C++ -*-===//
//
// Implements the analysis operators that compute the horizontal, vertical and
// combined advective CFL numbers, and their registration with the operator
// factory. See CFLNumberOps.h for the definitions.
//
//===----------------------------------------------------------------------===//

#include "operators/CFLNumberOps.h"
#include "AnalysisOpFactory.h"
#include "CFLNumber.h"
#include "OceanState.h"
#include "TimeStepper.h"
#include "VertAdv.h"

#include <limits>

namespace OMEGA {

namespace {

// Returns the full model time step in seconds
Real getModelTimeStep() {
   const TimeStepper *DefStepper = TimeStepper::getDefault();
   OMEGA_REQUIRE(DefStepper, "CFL number operators: no default TimeStepper "
                             "to take the time step from");
   R8 Dt;
   DefStepper->getTimeStep().get(Dt, TimeUnits::Seconds);
   return static_cast<Real>(Dt);
}

// Checks that an operator got the expected number of inputs
void checkNumInputs(const std::string &OpName,
                    const std::vector<std::string> &UpstreamNames,
                    std::size_t Expected) {
   if (UpstreamNames.size() != Expected) {
      ABORT_ERROR("{}: expected {} input Field(s) but got {}", OpName, Expected,
                  UpstreamNames.size());
   }
}

} // namespace

//------------------------------------------------------------------------------
// HorzCFLNumberOp

HorzCFLNumberOp::HorzCFLNumberOp(const std::vector<std::string> &UpstreamNames,
                                 Config Options)
    : AnalysisOperator(Name) {

   checkNumInputs(Name, UpstreamNames, 1);
   InputNames   = UpstreamNames;
   OutputNames  = {Name};
   InstanceName = Name;

   // The output has the dimensions and layout of the normal velocity
   auto VelField = Field::get(InputNames[0]);
   auto VelData  = VelField->getDataArray<Array2DReal>();
   std::vector<std::string> DimNames;
   VelField->getDimNames(DimNames);

   // CFL numbers are dimensionless and have no CF standard name
   const InheritedMetadata CFLMeta{"1", "", ""};
   auto OutputField = createOutputField(
       Name, "horizontal advective CFL number dt |u| / dcEdge", CFLMeta,
       static_cast<Real>(0), std::numeric_limits<Real>::max(), 2, DimNames);

   OutputData = Array2DReal(std::string(Name) + "_out", VelData.layout());
   OutputField->attachData<Array2DReal>(OutputData);
}

void HorzCFLNumberOp::compute(const TimeInstant &TimeStamp) {

   const Real Dt  = getModelTimeStep();
   auto NormalVel = Field::get(InputNames[0])->getDataArray<Array2DReal>();

   OMEGA_SCOPE(LocCFL, OutputData);
   OMEGA_SCOPE(LocDcEdge, Mesh->DcEdge);
   OMEGA_SCOPE(LocEdgeMask, VCoord->EdgeMask);

   parallelFor(
       "computeHorzCFLNumber", {Mesh->NEdgesAll, VCoord->NVertLayers},
       KOKKOS_LAMBDA(int IEdge, int K) {
          Real CFL = 0._Real;
          if (LocEdgeMask(IEdge, K) > 0) {
             CFL = horzCFLNumber(NormalVel(IEdge, K), LocDcEdge(IEdge), Dt);
          }
          LocCFL(IEdge, K) = CFL;
       });

   LastComputed  = TimeStamp;
   FieldComputed = true;
}

//------------------------------------------------------------------------------
// VertCFLNumberOp

VertCFLNumberOp::VertCFLNumberOp(const std::vector<std::string> &UpstreamNames,
                                 Config Options)
    : AnalysisOperator(Name) {

   checkNumInputs(Name, UpstreamNames, 2);
   InputNames   = UpstreamNames;
   OutputNames  = {Name};
   InstanceName = Name;

   // The output has the dimensions and layout of the vertical
   // pseudo-velocity, on cell interfaces
   auto VelField = Field::get(InputNames[0]);
   auto VelData  = VelField->getDataArray<Array2DReal>();
   std::vector<std::string> DimNames;
   VelField->getDimNames(DimNames);

   // CFL numbers are dimensionless and have no CF standard name
   const InheritedMetadata CFLMeta{"1", "", ""};
   auto OutputField = createOutputField(
       Name,
       "vertical advective CFL number dt |w| / h, with h the thinner of the "
       "two layers an interface separates",
       CFLMeta, static_cast<Real>(0), std::numeric_limits<Real>::max(), 2,
       DimNames);

   OutputData = Array2DReal(std::string(Name) + "_out", VelData.layout());
   OutputField->attachData<Array2DReal>(OutputData);
}

void VertCFLNumberOp::compute(const TimeInstant &TimeStamp) {

   const Real Dt = getModelTimeStep();
   auto VertVel  = Field::get(InputNames[0])->getDataArray<Array2DReal>();
   auto Thick    = Field::get(InputNames[1])->getDataArray<Array2DReal>();

   OMEGA_SCOPE(LocCFL, OutputData);
   OMEGA_SCOPE(LocMinLayerCell, VCoord->MinLayerCell);
   OMEGA_SCOPE(LocMaxLayerCell, VCoord->MaxLayerCell);

   // Only interfaces between two active layers have a nonzero velocity
   parallelFor(
       "computeVertCFLNumber", {Mesh->NCellsOwned, VCoord->NVertLayersP1},
       KOKKOS_LAMBDA(int ICell, int K) {
          Real CFL = 0._Real;
          if (K > LocMinLayerCell(ICell) && K <= LocMaxLayerCell(ICell)) {
             CFL = vertCFLNumber(VertVel(ICell, K), Thick(ICell, K - 1),
                                 Thick(ICell, K), Dt);
          }
          LocCFL(ICell, K) = CFL;
       });

   LastComputed  = TimeStamp;
   FieldComputed = true;
}

//------------------------------------------------------------------------------
// CFLNumberOp

CFLNumberOp::CFLNumberOp(const std::vector<std::string> &UpstreamNames,
                         Config Options)
    : AnalysisOperator(Name) {

   checkNumInputs(Name, UpstreamNames, 2);
   InputNames   = UpstreamNames;
   OutputNames  = {Name};
   InstanceName = Name;

   // The output is on cell layers: one fewer vertical entry than the
   // vertical CFL number on interfaces
   auto VertField = Field::get(InputNames[1]);
   auto VertData  = VertField->getDataArray<Array2DReal>();
   std::vector<std::string> DimNames;
   VertField->getDimNames(DimNames);
   DimNames[1] = "NVertLayers";

   // CFL numbers are dimensionless and have no CF standard name
   const InheritedMetadata CFLMeta{"1", "", ""};
   auto OutputField = createOutputField(
       Name,
       "combined advective CFL number: the largest horizontal CFL number "
       "over the edges of a cell layer plus the larger vertical CFL number "
       "of its top and bottom interfaces",
       CFLMeta, static_cast<Real>(0), std::numeric_limits<Real>::max(), 2,
       DimNames);

   OutputData = Array2DReal(std::string(Name) + "_out", VertData.extent(0),
                            VertData.extent(1) - 1);
   OutputField->attachData<Array2DReal>(OutputData);
}

void CFLNumberOp::compute(const TimeInstant &TimeStamp) {

   auto HorzCFL = Field::get(InputNames[0])->getDataArray<Array2DReal>();
   auto VertCFL = Field::get(InputNames[1])->getDataArray<Array2DReal>();

   OMEGA_SCOPE(LocCFL, OutputData);
   OMEGA_SCOPE(LocCellMask, VCoord->CellMask);
   OMEGA_SCOPE(LocNEdgesOnCell, Mesh->NEdgesOnCell);
   OMEGA_SCOPE(LocEdgesOnCell, Mesh->EdgesOnCell);

   // The horizontal CFL number is zero on inactive edge layers, so the
   // largest value over all of a cell's edges is over its active ones
   parallelFor(
       "computeCFLNumber", {Mesh->NCellsOwned, VCoord->NVertLayers},
       KOKKOS_LAMBDA(int ICell, int K) {
          Real CFL = 0._Real;
          if (LocCellMask(ICell, K) > 0) {
             Real HorzMax = 0._Real;
             for (int J = 0; J < LocNEdgesOnCell(ICell); ++J) {
                const I4 JEdge = LocEdgesOnCell(ICell, J);
                HorzMax        = Kokkos::max(HorzMax, HorzCFL(JEdge, K));
             }
             CFL = HorzMax +
                   Kokkos::max(VertCFL(ICell, K), VertCFL(ICell, K + 1));
          }
          LocCFL(ICell, K) = CFL;
       });

   LastComputed  = TimeStamp;
   FieldComputed = true;
}

//------------------------------------------------------------------------------
// Returns the Fields a CFL number operator reads

std::vector<std::string> cflNumberOpInputs(const std::string &OpName) {

   if (OpName == CFLNumberOp::Name) {
      return {HorzCFLNumberOp::Name, VertCFLNumberOp::Name};
   }

   if (OpName != HorzCFLNumberOp::Name && OpName != VertCFLNumberOp::Name) {
      return {};
   }

   const OceanState *State = OceanState::getDefault();
   OMEGA_REQUIRE(State, "{}: no default OceanState to read", OpName);

   if (OpName == HorzCFLNumberOp::Name) {
      return {State->NormalVelocityFldName};
   }

   const VertAdv *VAdv = VertAdv::getDefault();
   OMEGA_REQUIRE(VAdv, "{}: no default VertAdv to read", OpName);
   return {VAdv->TotalVertPseudoVelocityFldName, State->PseudoThicknessFldName};
}

//------------------------------------------------------------------------------
// Registers the operators for the Real 2D keys the factory builds from their
// primary input Field, in every memory location it supports

void registerCFLNumberOps() {

   // Build the keys from the factory's own list of array types, the same
   // way registerAllArrayVariants does, keeping only the Real 2D ones
   std::vector<std::string> ArrayKeys;
#define OMEGA_CFL_ARRAY_KEY(DType, Rank, MemLoc, ArrayT)           \
   if (Rank == 2 &&                                                \
       (DType == ArrayDataType::R4 || DType == ArrayDataType::R8)) \
      ArrayKeys.push_back(std::string(#ArrayT) + "_" + #MemLoc);
   OMEGA_ANALYSIS_ARRAY_TYPES(OMEGA_CFL_ARRAY_KEY)
#undef OMEGA_CFL_ARRAY_KEY

   for (const auto &Key : ArrayKeys) {
      AnalysisOpFactory::registerOperator(
          std::string(HorzCFLNumberOp::Name) + "_" + Key,
          [](const std::vector<std::string> &Names, Config Options) {
             return std::make_unique<HorzCFLNumberOp>(Names, Options);
          });
      AnalysisOpFactory::registerOperator(
          std::string(VertCFLNumberOp::Name) + "_" + Key,
          [](const std::vector<std::string> &Names, Config Options) {
             return std::make_unique<VertCFLNumberOp>(Names, Options);
          });
      AnalysisOpFactory::registerOperator(
          std::string(CFLNumberOp::Name) + "_" + Key,
          [](const std::vector<std::string> &Names, Config Options) {
             return std::make_unique<CFLNumberOp>(Names, Options);
          });
   }
}

} // end namespace OMEGA

//===----------------------------------------------------------------------===//
