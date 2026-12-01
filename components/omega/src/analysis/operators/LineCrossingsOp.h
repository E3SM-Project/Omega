#ifndef OMEGA_LINECROSSINGSOP_H
#define OMEGA_LINECROSSINGSOP_H

//===-- analysis/operators/LineCrossingsOp.h - Line crossings ---*- C++ -*-===//
//
/// \file
/// \brief Static owned-edge crossings of configured latitude lines.
///
/// The output Field contains compressed sparse row (CSR) offsets. Its
/// CrossingEdges and CrossingSigns metadata hold device arrays populated
/// during initialize(), not IO metadata. A downstream operator reads these only
/// after initialization. Coordinates are radians; configuration and the
/// LineLatitudes metadata are degrees.
//
//===----------------------------------------------------------------------===//

#include "AnalysisOperator.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <type_traits>

namespace OMEGA {

template <typename ArrayT> class LineCrossingsOp : public AnalysisOperator {
 public:
   LineCrossingsOp(const std::vector<std::string> &Names, Config Options)
       : AnalysisOperator("LineCrossings") {
      if constexpr (!std::is_floating_point_v<
                        typename ArrayT::non_const_value_type>) {
         ABORT_ERROR("LineCrossings: Requires floating-point coordinates");
      }
      InputNames = Names;
      if (Names.size() != 2) {
         ABORT_ERROR("LineCrossings: Requires latitude and longitude fields");
      }
      for (const auto &Name : Names) {
         std::vector<std::string> Dims;
         Field::get(Name)->getDimNames(Dims);
         if (Dims != std::vector<std::string>{"NCells"}) {
            ABORT_ERROR("LineCrossings: {} must be a 1D cell field", Name);
         }
      }
      // Read and check the family name and latitude bounds (degrees)
      std::string Family;
      Error Err = Options.get("FamilyName", Family);
      Err += Options.get("MinLat", MinLat);
      Err += Options.get("MaxLat", MaxLat);
      CHECK_ERROR_ABORT(Err,
                        "LineCrossings: Missing family or latitude bounds");
      if (Family.empty() ||
          Family.find_first_not_of("abcdefghijklmnopqrstuvwxyz"
                                   "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789") !=
              std::string::npos) {
         ABORT_ERROR("LineCrossings: FamilyName must be alphanumeric");
      }
      if (!std::isfinite(MinLat) || !std::isfinite(MaxLat) || MinLat < -90 ||
          MaxLat > 90 || MaxLat < MinLat) {
         ABORT_ERROR("LineCrossings: Invalid latitude bounds");
      }
      R8 Spacing      = 0;
      auto SpacingErr = Options.get("LatSpacing", Spacing);
      if (MinLat != MaxLat && SpacingErr.isFail()) {
         ABORT_ERROR("LineCrossings: A line family requires LatSpacing");
      }
      if (SpacingErr.isSuccess() && (!std::isfinite(Spacing) || Spacing <= 0)) {
         ABORT_ERROR("LineCrossings: LatSpacing must be positive");
      }
      // List the line latitudes, from MinLat in steps of LatSpacing up to
      // MaxLat
      R8 Count = MinLat == MaxLat ? 0 : (MaxLat - MinLat) / Spacing;
      if (Count > std::numeric_limits<I4>::max() - 2) {
         ABORT_ERROR("LineCrossings: Too many latitude lines");
      }
      const I4 N = static_cast<I4>(std::floor(
                       Count + 16 * std::numeric_limits<R8>::epsilon() *
                                   std::max(R8(1), Count))) +
                   1;
      for (I4 L = 0; L < N; ++L)
         Latitudes.push_back(std::min(MaxLat, MinLat + L * Spacing));

      // Read the optional longitude window; a span of 360 degrees or more
      // means all longitudes
      auto MinErr = Options.get("MinLon", MinLon);
      auto MaxErr = Options.get("MaxLon", MaxLon);
      if (MinErr.isSuccess() != MaxErr.isSuccess()) {
         ABORT_ERROR("LineCrossings: Specify both longitude bounds or neither");
      }
      AllLongitudes = MinErr.isFail();
      if (!AllLongitudes) {
         if (!std::isfinite(MinLon) || !std::isfinite(MaxLon) ||
             !std::isfinite(MaxLon - MinLon)) {
            ABORT_ERROR("LineCrossings: Invalid longitude bounds");
         }
         AllLongitudes = std::abs(MaxLon - MinLon) >= 360;
         LonWidth      = modulo360(MaxLon - MinLon);
      }

      // Output holds the CSR offsets, NumLines + 1 of them
      OutputNames  = {Names[0] + "_LineCrossings(" + Names[1] + ")_" + Family};
      InstanceName = OutputNames[0];
      applyOutputNameOverride(Options);
      const std::string Dim = OutputNames[0] + "Offsets";
      Dimension::create(Dim, N + 1);
      auto Output =
          Field::create(OutputNames[0], "Local CSR line offsets", "1", "",
                        I4(0), std::numeric_limits<I4>::max(), 1, {Dim});
      Offsets = Array1DI4(OutputNames[0], N + 1);
      Output->template attachData<Array1DI4>(Offsets);
      Output->addMetadata("LineLatitudes", Latitudes);
      Output->addMetadata("NumLines", N);
   }

   void initialize(const MachEnv *Env, const HorzMesh *Mesh,
                   const VertCoord *VCoord, Config Options) override {
      AnalysisOperator::initialize(Env, Mesh, VCoord, Options);
      // Built only once: the crossings depend only on the mesh
      if (Built)
         return;
      // Copy the cell coordinates and connectivity to the host and check sizes
      auto Lat = createHostMirrorCopy(
          Field::get(InputNames[0])->template getDataArray<ArrayT>());
      // Both coordinate operands use the same scalar type.
      auto LonField = Field::get(InputNames[1]);
      if (LonField->getType() != Field::get(InputNames[0])->getType()) {
         ABORT_ERROR("LineCrossings: Coordinate scalar types must match");
      }
      auto Lon =
          createHostMirrorCopy(LonField->template getDataArray<ArrayT>());
      using ScalarT   = typename ArrayT::non_const_value_type;
      ScalarT LatFill = FillValue<ScalarT>, LonFill = FillValue<ScalarT>;
      auto LatField = Field::get(InputNames[0]);
      if (LatField->hasMetadata("_FillValue"))
         LatField->getMetadata("_FillValue", LatFill);
      if (LonField->hasMetadata("_FillValue"))
         LonField->getMetadata("_FillValue", LonFill);
      auto Cells = createHostMirrorCopy(Mesh->CellsOnEdge);
      if (Lat.extent(0) < Mesh->NCellsAll || Lon.extent(0) < Mesh->NCellsAll ||
          Cells.extent(0) < Mesh->NEdgesOwned) {
         ABORT_ERROR("LineCrossings: Insufficient local coordinate extents");
      }
      auto HostOffsets = createHostMirrorCopy(Offsets);
      std::vector<I4> EdgeList, SignList;
      const R8 ToDegrees = 180 / std::acos(R8(-1));
      // For each line, record the owned edges that cross it, in local index
      // order
      for (std::size_t L = 0; L < Latitudes.size(); ++L) {
         const ScalarT Line = static_cast<ScalarT>(Latitudes[L] / ToDegrees);
         HostOffsets(L)     = static_cast<I4>(EdgeList.size());
         for (I4 E = 0; E < Mesh->NEdgesOwned; ++E) {
            const I4 C0 = Cells(E, 0), C1 = Cells(E, 1);
            // Skip edges with a missing neighbor, fill-valued or invalid
            // coordinates, or a cell outside the window
            if (C0 < 0 || C1 < 0 || C0 >= Mesh->NCellsAll ||
                C1 >= Mesh->NCellsAll)
               continue;
            if (Lat(C0) == LatFill || Lat(C1) == LatFill ||
                Lon(C0) == LonFill || Lon(C1) == LonFill)
               continue;
            const R8 A = Lat(C0) * ToDegrees;
            const R8 B = Lat(C1) * ToDegrees;
            const R8 X = Lon(C0) * ToDegrees;
            const R8 Y = Lon(C1) * ToDegrees;
            if (!std::isfinite(A) || !std::isfinite(B) || !std::isfinite(X) ||
                !std::isfinite(Y) || std::abs(A) > 90 || std::abs(B) > 90 ||
                !inLongitudeWindow(X) || !inLongitudeWindow(Y))
               continue;
            // An edge crosses if one cell is south of the line (<) and the
            // other is at or north of it (>=)
            if ((Lat(C0) < Line) == (Lat(C1) < Line))
               continue;
            if (EdgeList.size() >= std::numeric_limits<I4>::max()) {
               ABORT_ERROR("LineCrossings: CSR capacity exceeds I4 range");
            }
            EdgeList.push_back(E);
            // Sign is +1 if the edge points north (C0 south of C1), -1
            // otherwise
            SignList.push_back(A < B ? 1 : -1);
         }
      }
      // Copy the CSR arrays to the device and attach edges and signs to the
      // output Field
      HostOffsets(Latitudes.size()) = static_cast<I4>(EdgeList.size());
      Edges          = Array1DI4(OutputNames[0] + "Edges", EdgeList.size());
      Signs          = Array1DI4(OutputNames[0] + "Signs", SignList.size());
      auto HostEdges = createHostMirrorCopy(Edges);
      auto HostSigns = createHostMirrorCopy(Signs);
      for (std::size_t I = 0; I < EdgeList.size(); ++I) {
         HostEdges(I) = EdgeList[I];
         HostSigns(I) = SignList[I];
      }
      deepCopy(Offsets, HostOffsets);
      deepCopy(Edges, HostEdges);
      deepCopy(Signs, HostSigns);
      auto Output = Field::get(OutputNames[0]);
      Output->addMetadata("CrossingEdges", Edges);
      Output->addMetadata("CrossingSigns", Signs);
      Built = true;
   }

   void compute(const TimeInstant &TimeStamp) override {
      if (!Built) {
         ABORT_ERROR("LineCrossings: Must be initialized before compute");
      }
      // Crossings are static, so only the cache markers are updated
      LastComputed  = TimeStamp;
      FieldComputed = true;
   }

 private:
   static R8 modulo360(R8 Value) {
      R8 Result = std::fmod(Value, R8(360));
      return Result < 0 ? Result + 360 : Result;
   }
   bool inLongitudeWindow(R8 Lon) const {
      return AllLongitudes || modulo360(Lon - MinLon) <= LonWidth;
   }
   R8 MinLat, MaxLat;
   R8 MinLon = 0, MaxLon = 0, LonWidth = 0;
   bool AllLongitudes = true, Built = false;
   std::vector<R8> Latitudes;
   Array1DI4 Offsets, Edges, Signs;
};

} // namespace OMEGA

#endif
