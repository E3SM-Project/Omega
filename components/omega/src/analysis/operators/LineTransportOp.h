#ifndef OMEGA_LINETRANSPORTOP_H
#define OMEGA_LINETRANSPORTOP_H

//===-- analysis/operators/LineTransportOp.h - Line transport ---*- C++ -*-===//
/// \file
/// \brief Integrate signed edge transport below fixed elevations.
///
/// Inputs are transport (NEdges, layers), a LineCrossings CSR Field, and
/// geometric interfaces (NEdges, layers+1), in the same floating-point type.
/// Elevations is an explicit descending vector in metres. Output retains
/// transport units.
//===----------------------------------------------------------------------===//

#include "AnalysisOperator.h"
#include "Reductions.h"

#include <cmath>
#include <complex>
#include <limits>
#include <type_traits>

namespace OMEGA {

template <typename ArrayT> class LineTransportOp : public AnalysisOperator {
 public:
   using ScalarT = typename ArrayT::non_const_value_type;

   LineTransportOp(const std::vector<std::string> &Names, Config Options)
       : AnalysisOperator("LineTransport") {
      if constexpr (!std::is_floating_point_v<ScalarT>) {
         ABORT_ERROR("LineTransport: Requires floating-point transport");
      }
      InputNames = Names;
      if (Names.size() != 3) {
         ABORT_ERROR(
             "LineTransport: Requires transport, crossings, interfaces");
      }
      // Check transport and interfaces are on edges, with one more interface
      // than layers
      auto Transport  = Field::get(Names[0]);
      auto Interfaces = Field::get(Names[2]);
      std::vector<std::string> Dims, ZDims;
      Transport->getDimNames(Dims);
      Interfaces->getDimNames(ZDims);
      if (Dims.size() != 2 || ZDims.size() != 2 || Dims[0] != "NEdges" ||
          ZDims[0] != "NEdges" ||
          Transport->getType() != Interfaces->getType()) {
         ABORT_ERROR("LineTransport: Invalid transport/interface fields");
      }
      auto T = Transport->template getDataArray<ArrayT>();
      auto Z = Interfaces->template getDataArray<ArrayT>();
      if (Z.extent(0) != T.extent(0) || Z.extent(1) != T.extent(1) + 1) {
         ABORT_ERROR("LineTransport: Interfaces must bracket transport layers");
      }
      // Elevations come from a fixed list, or from a Field filled in later
      // (e.g. initial interfaces)
      const bool FromField =
          Options.get("ElevationField", ElevationFieldName).isSuccess();
      if (FromField) {
         auto TargetField = Field::get(ElevationFieldName);
         if (!TargetField || TargetField->getNumDims() != 1 ||
             TargetField->getType() != ArrayDataType::R8) {
            ABORT_ERROR("LineTransport: ElevationField must be a 1D R8 field");
         }
         Targets = TargetField->getDataArray<Array1DR8>();
         // Values may not exist until initial state or restart initialization.
         ElevationValues.resize(Targets.extent(0), FillValue<R8>);
         InputNames.push_back(ElevationFieldName);
      } else {
         Error Err = Options.get("Elevations", ElevationValues);
         CHECK_ERROR_ABORT(Err, "LineTransport: Elevations is required");
      }
      if (ElevationValues.empty()) {
         ABORT_ERROR("LineTransport: Elevations must not be empty");
      }
      for (std::size_t I = 0; I < ElevationValues.size(); ++I) {
         if (!FromField &&
             (!std::isfinite(ElevationValues[I]) ||
              (I > 0 && ElevationValues[I] >= ElevationValues[I - 1]))) {
            ABORT_ERROR("LineTransport: Elevations must descend strictly");
         }
      }
      auto Meta = Field::get(Names[1])->getAllMetadata();
      Latitudes = std::any_cast<std::vector<R8>>(Meta->at("LineLatitudes"));
      NLines    = static_cast<I4>(Latitudes.size());
      NZ        = static_cast<I4>(ElevationValues.size());
      if (NLines <= 0 || NZ > std::numeric_limits<I4>::max() / NLines) {
         ABORT_ERROR("LineTransport: Invalid output extents");
      }
      // Output is lines x elevations, with dimensions named after the output
      OutputNames  = {Names[0] + "_LineTransport(" + Names[1] + "," + Names[2] +
                      ")"};
      InstanceName = OutputNames[0];
      applyOutputNameOverride(Options);
      const std::string LineDim = OutputNames[0] + "Lines";
      const std::string ZDim    = OutputNames[0] + "Elevations";
      Dimension::create(LineDim, NLines);
      Dimension::create(ZDim, NZ);
      auto Out = createOutputField(
          OutputNames[0], "Negative northward transport below elevation",
          inheritMetadata(Names[0]), -std::numeric_limits<R8>::max(),
          std::numeric_limits<R8>::max(), 2, {LineDim, ZDim});
      Output = Array2DR8(OutputNames[0], NLines, NZ);
      Out->template attachData<Array2DR8>(Output);
      Out->addMetadata("LineLatitudes", Latitudes);
      Out->addMetadata("Elevations", ElevationValues);
      if (!FromField) {
         Targets = Array1DR8("LineTransportTargets", NZ);
         auto H  = createHostMirrorCopy(Targets);
         for (I4 I = 0; I < NZ; ++I)
            H(I) = ElevationValues[I];
         deepCopy(Targets, H);
      }
      TransportFill = FillValue<ScalarT>;
      InterfaceFill = FillValue<ScalarT>;
      if (Transport->hasMetadata("_FillValue"))
         Transport->getMetadata("_FillValue", TransportFill);
      if (Interfaces->hasMetadata("_FillValue"))
         Interfaces->getMetadata("_FillValue", InterfaceFill);
   }

   void initialize(const MachEnv *Env, const HorzMesh *Mesh,
                   const VertCoord *VCoord, Config Options) override {
      AnalysisOperator::initialize(Env, Mesh, VCoord, Options);
      NEdgesOwned = Mesh->NEdgesOwned;
      MinLayer    = VCoord->MinLayerEdgeBot;
      MaxLayer    = VCoord->MaxLayerEdgeTop;
      auto T      = Field::get(InputNames[0])->template getDataArray<ArrayT>();
      if (T.extent(0) < NEdgesOwned) {
         ABORT_ERROR("LineTransport: Insufficient transport edges");
      }
      if (T.extent(1) != VCoord->NVertLayers ||
          MinLayer.extent(0) < NEdgesOwned ||
          MaxLayer.extent(0) < NEdgesOwned) {
         ABORT_ERROR("LineTransport: Invalid active-layer extents");
      }
      // Resolve CSR arrays in compute: initialization order need not match
      // dependency order, and LineCrossings creates these during initialize.
   }

   void compute(const TimeInstant &TimeStamp) override {
      // If elevations come from a Field, read and check them now
      if (!ElevationFieldName.empty()) {
         auto H = createHostMirrorCopy(Targets);
         for (I4 I = 0; I < NZ; ++I) {
            if (H(I) == FillValue<R8> || !std::isfinite(H(I)) ||
                (I > 0 && H(I) >= H(I - 1))) {
               ABORT_ERROR("LineTransport: ElevationField is not initialized "
                           "with strictly descending elevations");
            }
            ElevationValues[I] = H(I);
         }
         Field::get(OutputNames[0])
             ->updateMetadata("Elevations", ElevationValues);
      }
      // Check the CSR arrays from LineCrossings
      auto Crossing = Field::get(InputNames[1]);
      auto Meta     = Crossing->getAllMetadata();
      auto Edges    = std::any_cast<Array1DI4>(Meta->at("CrossingEdges"));
      auto Signs    = std::any_cast<Array1DI4>(Meta->at("CrossingSigns"));
      auto Offsets  = Crossing->template getDataArray<Array1DI4>();
      auto T  = Field::get(InputNames[0])->template getDataArray<ArrayT>();
      auto Z  = Field::get(InputNames[2])->template getDataArray<ArrayT>();
      auto OH = createHostMirrorCopy(Offsets);
      auto EH = createHostMirrorCopy(Edges);
      auto SH = createHostMirrorCopy(Signs);
      if (OH.extent(0) != NLines + 1 || OH(0) != 0 ||
          OH(NLines) != Edges.extent(0) || Signs.extent(0) != Edges.extent(0)) {
         ABORT_ERROR("LineTransport: Invalid crossing CSR extents");
      }
      for (I4 L = 0; L < NLines; ++L) {
         if (OH(L) < 0 || OH(L + 1) < OH(L)) {
            ABORT_ERROR("LineTransport: Invalid crossing offsets");
         }
      }
      for (I4 J = 0; J < EH.extent_int(0); ++J) {
         if (EH(J) < 0 || EH(J) >= NEdgesOwned || std::abs(SH(J)) != 1) {
            ABORT_ERROR("LineTransport: Invalid owned crossing edge/sign");
         }
      }
      const I4 NK = T.extent_int(1);
      Array2DR8 Running("LineTransportRunning", NEdgesOwned, NK + 1);
      Array1DI4 Valid("LineTransportValid", NEdgesOwned);
      const ScalarT TF = TransportFill, ZF = InterfaceFill;
      OMEGA_SCOPE(KMin, MinLayer);
      OMEGA_SCOPE(KMax, MaxLayer);
      // Per edge: running transport from the sea floor up to each interface,
      // over active layers
      parallelFor(
          {NEdgesOwned}, KOKKOS_LAMBDA(int E) {
             const I4 First = KMin(E), Last = KMax(E);
             bool Good = First >= 0 && Last >= First && Last < NK;
             if (!Good) {
                Valid(E) = 0;
                return;
             }
             Running(E, Last + 1) = 0;
             for (I4 K = Last; K >= First; --K) {
                const R8 Top = Z(E, K), Bot = Z(E, K + 1), Flux = T(E, K);
                // An edge is invalid if any of its active-layer values is
                // missing or non-finite, or its interfaces don't descend
                if (Top == ZF || Bot == ZF || Flux == TF ||
                    !Kokkos::isfinite(Top) || !Kokkos::isfinite(Bot) ||
                    !Kokkos::isfinite(Flux) || Top < Bot ||
                    (Top == Bot && Flux != 0))
                   Good = false;
                Running(E, K) = Running(E, K + 1) + Flux;
             }
             Valid(E) = Good && Z(E, First) > Z(E, Last + 1);
          });
      Array2DR8 Hi("LineTransportHi", NLines, NZ);
      Array2DR8 Lo("LineTransportLo", NLines, NZ);
      Array2DI4 Wet("LineTransportWet", NLines, NZ);
      OMEGA_SCOPE(Elevations, Targets);
      // One thread per (line, elevation), adding up that line's edges in a
      // fixed order
      parallelFor(
          {NLines, NZ}, KOKKOS_LAMBDA(int L, int I) {
             R8 H = 0, Low = 0;
             I4 Count        = 0;
             const R8 Target = Elevations(I);
             for (I4 J = Offsets(L); J < Offsets(L + 1); ++J) {
                const I4 E = Edges(J);
                if (!Valid(E))
                   continue;
                const I4 First = KMin(E), Bottom = KMax(E) + 1;
                // Count edges whose water column contains this elevation, to
                // mask dry elevations
                if (Target >= Z(E, Bottom) && Target <= Z(E, First))
                   ++Count;
                // Above the column: take the whole column's transport. Within
                // it: interpolate inside the layer
                R8 Flux = 0;
                if (Target >= Z(E, First)) {
                   Flux = Running(E, First);
                } else if (Target > Z(E, Bottom)) {
                   // Binary search the descending interfaces. Repeated
                   // interfaces have zero transport and never require division
                   // by zero.
                   I4 A = First, B = Bottom;
                   while (B - A > 1) {
                      const I4 Mid = (A + B) / 2;
                      if (Z(E, Mid) >= Target)
                         A = Mid;
                      else
                         B = Mid;
                   }
                   Flux = Running(E, B) +
                          T(E, A) * ((Target - Z(E, B)) / (Z(E, A) - Z(E, B)));
                }
                // Add the edge's signed transport to a double-double sum
                sumDDLocal(H, Low, Signs(J) > 0 ? Flux : -Flux);
             }
             Hi(L, I)  = H;
             Lo(L, I)  = Low;
             Wet(L, I) = Count;
          });
      // Sum the partial sums across ranks with globalSumDD; negate the sum,
      // or write fill if no edge was wet
      auto HH = createHostMirrorCopy(Hi), LH = createHostMirrorCopy(Lo);
      auto WH = createHostMirrorCopy(Wet);
      std::vector<std::complex<double>> Partials(NLines * NZ);
      std::vector<I4> Counts(NLines * NZ);
      for (I4 L = 0; L < NLines; ++L)
         for (I4 I = 0; I < NZ; ++I) {
            Partials[L * NZ + I] = {HH(L, I), LH(L, I)};
            Counts[L * NZ + I]   = WH(L, I);
         }
      const auto Global    = globalSumDD(Partials, Comm);
      const auto GlobalWet = globalSum(Counts, Comm);
      auto OutH            = createHostMirrorCopy(Output);
      for (I4 L = 0; L < NLines; ++L)
         for (I4 I = 0; I < NZ; ++I)
            OutH(L, I) =
                GlobalWet[L * NZ + I] ? -Global[L * NZ + I] : FillValue<R8>;
      deepCopy(Output, OutH);
      LastComputed  = TimeStamp;
      FieldComputed = true;
   }

 private:
   I4 NLines = 0, NZ = 0, NEdgesOwned = 0;
   ScalarT TransportFill, InterfaceFill;
   std::vector<R8> Latitudes, ElevationValues;
   std::string ElevationFieldName;
   Array1DR8 Targets;
   Array1DI4 MinLayer, MaxLayer;
   Array2DR8 Output;
};

} // namespace OMEGA
#endif
