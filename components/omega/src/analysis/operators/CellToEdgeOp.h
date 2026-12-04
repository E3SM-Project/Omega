#ifndef OMEGA_CELLTOEDGEOP_H
#define OMEGA_CELLTOEDGEOP_H

//===-- analysis/operators/CellToEdgeOp.h - Cell interpolation --*- C++ -*-===//
//
/// \file
/// \brief Arithmetic interpolation from cells to owned edges.
///
/// Supports floating-point fields of rank 1 (NCells), rank 2 (NCells, ...),
/// and rank 3 (..., NCells, ...). Other dimensions and metadata are retained.
/// Input halos must be current before compute(). Missing neighbors or input
/// fill values yield an output fill value. No active-layer mask is applied:
/// geometric interfaces, including the bottom interface, must be preserved.
//
//===----------------------------------------------------------------------===//

#include "AnalysisOperator.h"
#include "FillValues.h"

#include <limits>
#include <type_traits>

namespace OMEGA {

template <typename ArrayT> class CellToEdgeOp : public AnalysisOperator {
 public:
   using ScalarT               = typename ArrayT::non_const_value_type;
   static constexpr I4 Rank    = ArrayT::rank;
   static constexpr I4 CellDim = Rank == 3 ? 1 : 0;

   CellToEdgeOp(const std::vector<std::string> &UpstreamNames, Config Options)
       : AnalysisOperator("CellToEdge") {
      // Check the input is a floating-point field with an NCells dimension
      if constexpr (!std::is_floating_point_v<ScalarT>) {
         ABORT_ERROR("CellToEdge: Requires a floating-point input field");
      }
      InputNames = UpstreamNames;
      if (InputNames.size() != 1) {
         ABORT_ERROR("CellToEdge: Requires exactly one input field");
      }
      auto Input = Field::get(InputNames[0]);
      std::vector<std::string> Dims;
      Input->getDimNames(Dims);
      if (Dims.size() != Rank || Dims[CellDim] != "NCells") {
         ABORT_ERROR("CellToEdge: Invalid cell dimension in {}", InputNames[0]);
      }

      // Output keeps the input's shape and metadata, with NEdges in place of
      // NCells
      auto Data    = Input->template getDataArray<ArrayT>();
      auto Layout  = Data.layout();
      auto EdgeDim = Dimension::get("NEdges");
      if (!EdgeDim) {
         ABORT_ERROR("CellToEdge: NEdges dimension is not defined");
      }
      Layout.dimension[CellDim] = EdgeDim->getLengthLocal();
      OutputNames               = {InputNames[0] + "_CellToEdge"};
      InstanceName              = OutputNames[0];
      applyOutputNameOverride(Options);
      Dims[CellDim] = "NEdges";
      auto Output   = createOutputField(
          OutputNames[0], "Cell-to-edge mean of " + InputNames[0],
          inheritMetadata(InputNames[0]),
          std::numeric_limits<ScalarT>::lowest(),
          std::numeric_limits<ScalarT>::max(), Rank, Dims);
      OutputData = ArrayT(OutputNames[0], Layout);
      Output->template attachData<ArrayT>(OutputData);
      // Remember the input's fill value so missing cells can be detected
      InputFill = FillValue<ScalarT>;
      if (Input->hasMetadata("_FillValue")) {
         Input->getMetadata("_FillValue", InputFill);
      }
   }

   void initialize(const MachEnv *Env, const HorzMesh *Mesh,
                   const VertCoord *VCoord, Config Options) override {
      AnalysisOperator::initialize(Env, Mesh, VCoord, Options);
      // Store edge-to-cell connectivity and check the local array sizes
      CellsOnEdge = Mesh->CellsOnEdge;
      NEdgesOwned = Mesh->NEdgesOwned;
      NCellsAll   = Mesh->NCellsAll;
      auto Data   = Field::get(InputNames[0])->template getDataArray<ArrayT>();
      if (Data.extent(CellDim) < NCellsAll ||
          OutputData.extent(CellDim) < NEdgesOwned ||
          CellsOnEdge.extent(0) < NEdgesOwned) {
         ABORT_ERROR("CellToEdge: Insufficient local mesh extents");
      }
   }

   void compute(const TimeInstant &TimeStamp) override {
      auto Input = Field::get(InputNames[0])->template getDataArray<ArrayT>();
      OMEGA_SCOPE(Output, OutputData);
      OMEGA_SCOPE(Cells, CellsOnEdge);
      const I4 NumCells     = NCellsAll;
      const ScalarT Missing = InputFill;
      // Refill halos and padding as well as missing owned-edge values.
      deepCopy(OutputData, FillValue<ScalarT>);
      const I4 NFirst = Rank == 3 ? Input.extent(0) : 1;
      const I4 NLast  = Rank > 1 ? Input.extent(Rank - 1) : 1;
      // One thread per (leading index, owned edge, trailing index)
      parallelFor(
          {NFirst, NEdgesOwned, NLast}, KOKKOS_LAMBDA(int I, int Edge, int K) {
             const I4 C0 = Cells(Edge, 0);
             const I4 C1 = Cells(Edge, 1);
             // Skip edges with a missing or out-of-range neighbor; the output
             // keeps its fill value
             if (C0 < 0 || C1 < 0 || C0 >= NumCells || C1 >= NumCells)
                return;
             ScalarT A, B;
             if constexpr (Rank == 1) {
                A = Input(C0);
                B = Input(C1);
             } else if constexpr (Rank == 2) {
                A = Input(C0, K);
                B = Input(C1, K);
             } else {
                A = Input(I, C0, K);
                B = Input(I, C1, K);
             }
             // NaN fill values are also treated as missing.
             if (A == Missing || B == Missing || A != A || B != B)
                return;
             // Average the two cells' values
             const ScalarT Mean = ScalarT(0.5) * A + ScalarT(0.5) * B;
             if constexpr (Rank == 1)
                Output(Edge) = Mean;
             else if constexpr (Rank == 2)
                Output(Edge, K) = Mean;
             else
                Output(I, Edge, K) = Mean;
          });
      LastComputed  = TimeStamp;
      FieldComputed = true;
   }

 private:
   ArrayT OutputData;
   Array2DI4 CellsOnEdge;
   I4 NEdgesOwned = 0;
   I4 NCellsAll   = 0;
   ScalarT InputFill;
};

} // namespace OMEGA

#endif
