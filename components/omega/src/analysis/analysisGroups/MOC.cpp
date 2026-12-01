//===-- analysis/analysisGroups/MOC.cpp - Line-based MOC --------*- C++ -*-===//
//
// Builds the MOC group: a shared elevation grid, shared transport and edge
// interface chains, and per-family line crossings and streamfunctions.
//
//===----------------------------------------------------------------------===//
#include "analysisGroups/MOC.h"
#include "IOStream.h"
#include "Reductions.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <set>

namespace OMEGA {

MOC::MOC(const std::string &Name, Config &Options, Analysis *Manager) {
   GroupName      = Name;
   auto VC        = VertCoord::getDefault();
   auto Mesh      = HorzMesh::getDefault();
   bool Reference = false;
   // Elevations are either frozen initial interfaces or a piecewise grid
   Options.get("UseReferenceInterfaces", Reference);
   std::vector<R8> Elevations;
   if (Reference) {
      // One entry per layer interface, filled in later by finalizeInit()
      Elevations.resize(VC->NVertLayersP1, FillValue<R8>);
   } else {
      // Read and check the piecewise spacing and the depths where it changes
      std::vector<R8> Spacing, Breaks;
      Error Err = Options.get("ElevationSpacing", Spacing);
      CHECK_ERROR_ABORT(Err, "MOC: ElevationSpacing is required");
      Options.get("SpacingBreakDepths", Breaks);
      if (Spacing.empty() || Spacing.size() != Breaks.size() + 1)
         ABORT_ERROR("MOC: Need one spacing per depth interval");
      for (R8 Step : Spacing)
         if (!std::isfinite(Step) || Step <= 0)
            ABORT_ERROR("MOC: ElevationSpacing must be positive");
      for (std::size_t I = 0; I < Breaks.size(); ++I)
         if (!std::isfinite(Breaks[I]) || Breaks[I] <= 0 ||
             (I > 0 && Breaks[I] <= Breaks[I - 1]))
            ABORT_ERROR("MOC: SpacingBreakDepths must increase");
      // Find the deepest sea floor over all ranks; the grid stops there
      auto Bottom = createHostMirrorCopy(VC->BottomGeomDepth);
      R8 Depth    = 0;
      for (I4 C = 0; C < Mesh->NCellsOwned; ++C)
         if (Bottom(C) != FillValueReal && std::isfinite(Bottom(C)))
            Depth = std::max(Depth, R8(Bottom(C)));
      const R8 Deepest = globalMaxVal(Depth, MachEnv::getDefault()->getComm());
      if (Deepest <= 0)
         ABORT_ERROR("MOC: No valid bottom depth for elevation grid");
      // Step down from 0 by each spacing until its break depth, then add the
      // break depth itself
      Depth = 0;
      Elevations.push_back(0);
      for (std::size_t I = 0; I < Spacing.size() && Depth < Deepest; ++I) {
         const R8 End =
             I < Breaks.size() ? std::min(Deepest, Breaks[I]) : Deepest;
         while (Depth + Spacing[I] <= End) {
            if (Depth + Spacing[I] <= Depth)
               ABORT_ERROR("MOC: Spacing cannot advance elevation grid");
            Depth += Spacing[I];
            Elevations.push_back(-Depth);
         }
         if (I < Breaks.size() && Breaks[I] < Deepest && Depth < End) {
            Depth = End;
            Elevations.push_back(-Depth);
         }
      }
   }
   // Shared elevation Field, read by every family's LineTransport
   const std::string GridName = Name + "Elevation";
   Dimension::create(GridName, static_cast<I4>(Elevations.size()));
   auto Grid = Field::create(GridName, "Fixed MOC elevation", "m", "", R8(-1e5),
                             R8(1e5), 1, {GridName});
   Array1DR8 GridData(GridName, Elevations.size());
   Grid->attachData<Array1DR8>(GridData);
   Grid->addMetadata("positive", std::string("up"));
   if (Reference) {
      // Save the frozen grid in restarts and fill it once the state is read
      Grid->setOptionalRead(true);
      if (!FieldGroup::exists("Restart"))
         FieldGroup::create("Restart");
      FieldGroup::addFieldToGroup(GridName, "Restart");
      Manager->addStateInitTask([GridName](bool ReadRestart) {
         MOC::initializeReferenceElevations(GridName, ReadRestart);
      });
   } else {
      // The piecewise grid is known now, so copy it to the device
      auto H = createHostMirrorCopy(GridData);
      for (std::size_t I = 0; I < Elevations.size(); ++I)
         H(I) = Elevations[I];
      deepCopy(GridData, H);
   }

   // Edge transport and edge interfaces, shared by all families
   const std::string Transport =
       "FluxPseudoThickEdge_BinaryMultiply(NormalTransportVelocity)"
       "_BinaryMultiply(DvEdge)";
   const std::string Interfaces = "GeomZInterface_CellToEdge";
   Manager->parseChainAndBuildOps(Transport);
   Manager->parseChainAndBuildOps(Interfaces);
   Config Lines("Lines");
   Error Err = Options.get(Lines);
   CHECK_ERROR_ABORT(Err, "MOC: Lines is required");
   std::vector<std::string> Stems, Coordinates;
   std::vector<Config> ChainConfigs;
   // For each family: crossings, transport below each elevation, conversion
   // to Sv
   for (auto It = Lines.begin(); It != Lines.end(); ++It) {
      std::string Family;
      Lines.getName(It, Family);
      Config FamilyOptions(Family);
      Lines.get(FamilyOptions);
      FamilyOptions.add("FamilyName", Family);
      // Give the output a family-specific name so families don't share
      // crossings
      const std::string CrossingName = Name + "Crossings" + Family;
      FamilyOptions.add("OutputName", CrossingName);
      Manager->registerAnalysisOp("LineCrossings", {"LatCell", "LonCell"},
                                  FamilyOptions);
      const std::string Raw = Name + "Transport" + Family;
      Manager->registerAnalysisOp(
          "LineTransport", {Transport, CrossingName, Interfaces},
          makeOpConfig(opParam("ElevationField", GridName),
                       opParam("OutputName", Raw)));
      // Time means are appended later; IOName gives the short output name
      Stems.push_back(Raw + "_ScalarMultiply(1.0e-6)");
      ChainConfigs.push_back(
          makeOpConfig(opParam("IOName", "MOC_streamfunction_" + Family)));

      auto Meta = Field::get(CrossingName)->getAllMetadata();
      auto Latitudes =
          std::any_cast<std::vector<R8>>(Meta->at("LineLatitudes"));
      std::vector<std::string> Dims;
      Field::get(Raw)->getDimNames(Dims);
      // Latitude coordinate on the family's line dimension
      const std::string LatName = Name + "Latitude" + Family;
      auto Lat = Field::create(LatName, "MOC line latitude", "degrees_north",
                               "latitude", R8(-90), R8(90), 1, {Dims[0]});
      Array1DR8 LatData(LatName, Latitudes.size());
      Lat->attachData<Array1DR8>(LatData);
      auto H = createHostMirrorCopy(LatData);
      for (std::size_t I = 0; I < Latitudes.size(); ++I)
         H(I) = Latitudes[I];
      deepCopy(LatData, H);
      Coordinates.push_back(LatName);
      // Elevation coordinate on the family's elevation dimension, sharing the
      // grid's data
      const std::string ZName = Name + "Elevation" + Family;
      auto Z = Field::create(ZName, "Fixed MOC elevation", "m", "", R8(-1e5),
                             R8(1e5), 1, {Dims[1]});
      Z->attachData<Array1DR8>(GridData, false);
      Z->addMetadata("positive", std::string("up"));
      Coordinates.push_back(ZName);
   }
   if (Stems.empty())
      ABORT_ERROR("MOC: At least one line family is required");
   // Add the time means and snapshots, and create the output streams
   buildTemporalChains(Stems, Options, Manager, ChainConfigs);
   createAnalysisGroupStreams(Name, Options, Manager);
   // Add the coordinates to every stream the group writes
   std::set<std::string> Streams;
   for (const auto &Info : OpChainInfos)
      Streams.insert(Name + "_" + Info.FreqStr +
                     (Info.IsTimeReduction ? "TimeStats" : "Instants"));
   for (const auto &Stream : Streams)
      for (const auto &Coordinate : Coordinates)
         IOStream::get(Stream)->addField(Coordinate);
}

void MOC::initializeReferenceElevations(const std::string &Name,
                                        bool ReadRestart) {
   auto Mesh = HorzMesh::getDefault();
   auto VC   = VertCoord::getDefault();
   auto Data = Field::get(Name)->getDataArray<Array1DR8>();
   auto H    = createHostMirrorCopy(Data);
   // On restart, check the grid read from the file; never recompute it
   if (ReadRestart) {
      for (I4 K = 0; K < H.extent_int(0); ++K)
         if (H(K) == FillValue<R8> || !std::isfinite(H(K)) ||
             (K > 0 && H(K) >= H(K - 1)))
            ABORT_ERROR("MOC: Invalid/missing restart elevation grid {}", Name);
      return;
   }
   // Area-weighted mean of each initial interface over cells where it is
   // active
   auto Z    = createHostMirrorCopy(VC->GeomZInterface);
   auto Min  = createHostMirrorCopy(VC->MinLayerCell);
   auto Max  = createHostMirrorCopy(VC->MaxLayerCell);
   auto Area = createHostMirrorCopy(Mesh->AreaCell);
   std::vector<std::complex<double>> Sums(2 * H.extent(0), {0, 0});
   for (I4 K = 0; K < H.extent_int(0); ++K)
      for (I4 C = 0; C < Mesh->NCellsOwned; ++C)
         if (K >= Min(C) && K <= Max(C) + 1 && Z(C, K) != FillValueReal &&
             std::isfinite(Z(C, K))) {
            sumDDLocal(Sums[2 * K], R8(Area(C)) * R8(Z(C, K)));
            sumDDLocal(Sums[2 * K + 1], R8(Area(C)));
         }
   // Reproducible sums across ranks, then divide; interfaces must descend
   auto Global = globalSumDD(Sums, MachEnv::getDefault()->getComm());
   for (I4 K = 0; K < H.extent_int(0); ++K) {
      if (Global[2 * K + 1] <= 0)
         ABORT_ERROR("MOC: No initial geometry for reference interface {}", K);
      H(K) = Global[2 * K] / Global[2 * K + 1];
      if (K > 0 && H(K) >= H(K - 1))
         ABORT_ERROR("MOC: Initial mean interfaces do not descend");
   }
   deepCopy(Data, H);
}
} // namespace OMEGA
