//===-- ocn/StateValidation.cpp - ocean state validation --------*- C++ -*-===//
//
// Validates ocean state fields by checking for NaN values and
// out-of-bounds conditions. Abort behaviour is controlled at runtime via the
// YAML options Omega::State::Validation::AbortOnNan (default true) and
// Omega::State::Validation::AbortOnOOB (default false). When an abort flag is
// set a critical error log with backtrace is emitted and Error::abort is
// called; otherwise a CRITICAL log message is written and execution continues.
//
// Also finds the largest horizontal and vertical advective CFL numbers and
// warns when they exceed Omega::State::Validation::HorzCFLWarnThreshold and
// VertCFLWarnThreshold (default 1).
//
//===----------------------------------------------------------------------===//

#include "StateValidation.h"

#include "AuxiliaryState.h"
#include "CFLNumber.h"
#include "Config.h"
#include "DataTypes.h"
#include "Decomp.h"
#include "Eos.h"
#include "Error.h"
#include "GlobalConstants.h"
#include "HorzMesh.h"
#include "Logging.h"
#include "MachEnv.h"
#include "OceanState.h"
#include "OmegaKokkos.h"
#include "Reductions.h"
#include "Tracers.h"
#include "VertAdv.h"
#include "VertCoord.h"
#include "mpi.h"

#include <cmath>
#include <cpptrace/cpptrace.hpp>
#include <string>
#include <utility>

namespace OMEGA {

struct ValidationOptions {
   bool AbortOnOOB = false;
   bool AbortOnNan = true;
   // Warn when a CFL number exceeds its threshold; zero or less turns the
   // check off
   R8 HorzCFLWarnThreshold = 1.0;
   R8 VertCFLWarnThreshold = 1.0;
};

static ValidationOptions getValidationOptions() {
   ValidationOptions AbortConfig;

   Config *OmegaConfig = Config::getOmegaConfig();
   if (!OmegaConfig) {
      return AbortConfig;
   }

   Config StateConfig("State");
   if (!OmegaConfig->get(StateConfig).isSuccess()) {
      return AbortConfig;
   }

   Config ValidationConfig("Validation");
   if (!StateConfig.get(ValidationConfig).isSuccess()) {
      return AbortConfig;
   }

   ValidationConfig.get("AbortOnOOB", AbortConfig.AbortOnOOB);
   ValidationConfig.get("AbortOnNan", AbortConfig.AbortOnNan);
   ValidationConfig.get("HorzCFLWarnThreshold",
                        AbortConfig.HorzCFLWarnThreshold);
   ValidationConfig.get("VertCFLWarnThreshold",
                        AbortConfig.VertCFLWarnThreshold);

   return AbortConfig;
}

//------------------------------------------------------------------------------
// Helper: abort with a message and backtrace. Error::abort is used rather
// than MPI_Abort so that a single-task run exits instead of hanging.
static void abortWithMessage(const std::string &Msg) {
   LOG_CRITICAL("{}", Msg);
   cpptrace::generate_trace().print();
   Error::abort();
}

//------------------------------------------------------------------------------
// Helper: count NaN entries and out-of-range entries in a 2-D Real device
// array over the first NCells/NEdges rows and NVert columns, restricted to
// active cells (CellMask > 0).
// Returns {NaNCount, OutOfRangeCount}.
static std::pair<I4, I4> checkArray2D(const Array2DReal &Arr, I4 NRows,
                                      I4 NCols, Real MinVal, Real MaxVal,
                                      bool CheckMin,
                                      const Array2DReal &CellMask) {
   I4 NaNCount        = 0;
   I4 OutOfRangeCount = 0;

   parallelReduce(
       "CheckNaN", {NRows, NCols},
       KOKKOS_LAMBDA(int Row, int Col, int &Accum) {
          if (CellMask(Row, Col) == 0) {
             return;
          }
          Real Val = Arr(Row, Col);
          if (Kokkos::isnan(Val)) {
             ++Accum;
          }
       },
       NaNCount);

   parallelReduce(
       "CheckBounds", {NRows, NCols},
       KOKKOS_LAMBDA(int Row, int Col, int &Accum) {
          if (CellMask(Row, Col) == 0) {
             return;
          }
          Real Val = Arr(Row, Col);
          if (!Kokkos::isnan(Val)) {
             if (Val > MaxVal) {
                ++Accum;
             } else if (CheckMin && Val < MinVal) {
                ++Accum;
             }
          }
       },
       OutOfRangeCount);

   return {NaNCount, OutOfRangeCount};
}

//------------------------------------------------------------------------------
// Helper: count NaN and out-of-range entries for a single tracer (row = cell,
// col = vert) extracted from the 3-D tracer array at the given tracer index,
// restricted to active cells (CellMask > 0).
static std::pair<I4, I4> checkTracerArray(const Array3DReal &Tracers3D,
                                          I4 TracerIdx, I4 NCells, I4 NVert,
                                          Real MinVal, Real MaxVal,
                                          const Array2DReal &CellMask) {
   I4 NaNCount        = 0;
   I4 OutOfRangeCount = 0;

   parallelReduce(
       "CheckTracerNaN", {NCells, NVert},
       KOKKOS_LAMBDA(int Cell, int K, int &Accum) {
          if (CellMask(Cell, K) == 0) {
             return;
          }
          Real Val = Tracers3D(TracerIdx, Cell, K);
          if (Kokkos::isnan(Val)) {
             ++Accum;
          }
       },
       NaNCount);

   parallelReduce(
       "CheckTracerBounds", {NCells, NVert},
       KOKKOS_LAMBDA(int Cell, int K, int &Accum) {
          if (CellMask(Cell, K) == 0) {
             return;
          }
          Real Val = Tracers3D(TracerIdx, Cell, K);
          if (!Kokkos::isnan(Val)) {
             if (Val < MinVal || Val > MaxVal) {
                ++Accum;
             }
          }
       },
       OutOfRangeCount);

   return {NaNCount, OutOfRangeCount};
}

//------------------------------------------------------------------------------
/// Check ocean state fields for NaN and out-of-bounds conditions.
/// Only active cells (where CellMask > 0) are checked.
/// Returns the total count of errors found; does not abort.
std::pair<I4, I4> checkOceanState(const OceanState *State,
                                  const AuxiliaryState *AuxState,
                                  const VertCoord *VCoord, I4 TimeLevel) {

   I4 TotalNaNs = 0;
   I4 TotalOOBs = 0;

   const Array2DReal &CellMask = VCoord->CellMask;

   // -------------------------------------------------------------------------
   // PseudoThickness: valid range [1e-10, 1000]
   // -------------------------------------------------------------------------
   {
      Array2DReal PseudoThick = State->getPseudoThickness(TimeLevel);
      auto [NaNs, OOB] =
          checkArray2D(PseudoThick, State->NCellsOwned, State->NVertLayers,
                       static_cast<Real>(1e-10), static_cast<Real>(1000.0),
                       /*CheckMin=*/true, CellMask);

      if (NaNs > 0) {
         LOG_CRITICAL(
             "StateValidation: PseudoThickness contains {} NaN value(s)", NaNs);
         TotalNaNs += NaNs;
      }
      if (OOB > 0) {
         LOG_CRITICAL(
             "StateValidation: PseudoThickness has {} value(s) outside "
             "valid range [1e-10, 1000]",
             OOB);
         TotalOOBs += OOB;
      }
   }

   // -------------------------------------------------------------------------
   // KineticEnergyCell: valid range [0, 10]
   // -------------------------------------------------------------------------
   {
      const Array2DReal &KE = AuxState->KineticAux.KineticEnergyCell;
      auto [NaNs, OOB] =
          checkArray2D(KE, State->NCellsOwned, State->NVertLayers,
                       static_cast<Real>(0.0), static_cast<Real>(10.0),
                       /*CheckMin=*/true, CellMask);

      if (NaNs > 0) {
         LOG_CRITICAL(
             "StateValidation: KineticEnergyCell contains {} NaN value(s)",
             NaNs);
         TotalNaNs += NaNs;
      }
      if (OOB > 0) {
         LOG_CRITICAL(
             "StateValidation: KineticEnergyCell has {} value(s) outside "
             "valid range [0, 10]",
             OOB);
         TotalOOBs += OOB;
      }
   }

   // -------------------------------------------------------------------------
   // Temperature tracer: valid range [-10, 50]
   // -------------------------------------------------------------------------
   if (Tracers::IndxTemp != -1) {
      Array3DReal AllTracers = Tracers::getAll(TimeLevel);
      auto [NaNs, OOB]       = checkTracerArray(
          AllTracers, Tracers::IndxTemp, State->NCellsOwned, State->NVertLayers,
          static_cast<Real>(-10.0), static_cast<Real>(50.0), CellMask);

      if (NaNs > 0) {
         LOG_CRITICAL("StateValidation: Temperature contains {} NaN value(s)",
                      NaNs);
         TotalNaNs += NaNs;
      }
      if (OOB > 0) {
         LOG_CRITICAL("StateValidation: Temperature has {} value(s) outside "
                      "valid range [-10, 50]",
                      OOB);
         TotalOOBs += OOB;
      }
   }

   // -------------------------------------------------------------------------
   // Salinity tracer: valid range [-2, 60]
   // -------------------------------------------------------------------------
   if (Tracers::IndxSalt != -1) {
      Array3DReal AllTracers = Tracers::getAll(TimeLevel);
      auto [NaNs, OOB]       = checkTracerArray(
          AllTracers, Tracers::IndxSalt, State->NCellsOwned, State->NVertLayers,
          static_cast<Real>(-2.0), static_cast<Real>(60.0), CellMask);

      if (NaNs > 0) {
         LOG_CRITICAL("StateValidation: Salinity contains {} NaN value(s)",
                      NaNs);
         TotalNaNs += NaNs;
      }
      if (OOB > 0) {
         LOG_CRITICAL("StateValidation: Salinity has {} value(s) outside "
                      "valid range [-2, 60]",
                      OOB);
         TotalOOBs += OOB;
      }
   }

   return {TotalNaNs, TotalOOBs};
}

//------------------------------------------------------------------------------
// CFL numbers
//
// Each task finds its largest CFL number with a max-loc reduction over a
// flattened (entity, vertical index) range. One MPI_MAXLOC allreduce over both
// numbers then finds the global maxima and the tasks that own them, and only
// when a location is wanted does the owning task broadcast it.

namespace {

// This task's largest CFL number and its flattened index Entity * NVert + K,
// or a value of -1 and an index of -1 if it has no active points
struct LocalCFLMax {
   Real Value = -1;
   I4 FlatIdx = -1;
};

using MaxLocReducer = Kokkos::MaxLoc<Real, I4>;
using MaxLocValue   = MaxLocReducer::value_type;

LocalCFLMax toLocalMax(const MaxLocValue &Result) {
   // An empty range leaves the reducer's identity, the lowest Real
   if (!(Result.val >= 0)) {
      return {};
   }
   return {Result.val, Result.loc};
}

// Largest Dt |u| / dcEdge over owned edges and active layers
LocalCFLMax findLocalMaxHorzCFL(const Array2DReal &NormalVel,
                                const HorzMesh *Mesh, const VertCoord *VCoord,
                                const Real Dt) {
   const I4 NVert = VCoord->NVertLayers;
   OMEGA_SCOPE(LocDcEdge, Mesh->DcEdge);
   OMEGA_SCOPE(LocEdgeMask, VCoord->EdgeMask);

   MaxLocValue Result;
   parallelReduce(
       "findMaxHorzCFL", {Mesh->NEdgesOwned * NVert},
       KOKKOS_LAMBDA(int I, MaxLocValue &Accum) {
          const int IEdge = I / NVert;
          const int K     = I - IEdge * NVert;
          if (LocEdgeMask(IEdge, K) > 0) {
             const Real CFL =
                 horzCFLNumber(NormalVel(IEdge, K), LocDcEdge(IEdge), Dt);
             if (CFL > Accum.val) {
                Accum.val = CFL;
                Accum.loc = I;
             }
          }
       },
       MaxLocReducer(Result));

   return toLocalMax(Result);
}

// Largest Dt |w| / min(h(K-1), h(K)) over the interfaces between active
// layers of owned cells
LocalCFLMax findLocalMaxVertCFL(const Array2DReal &VertVel,
                                const Array2DReal &Thick, const HorzMesh *Mesh,
                                const VertCoord *VCoord, const Real Dt) {
   const I4 NVert = VCoord->NVertLayersP1;
   OMEGA_SCOPE(LocMinLayerCell, VCoord->MinLayerCell);
   OMEGA_SCOPE(LocMaxLayerCell, VCoord->MaxLayerCell);

   MaxLocValue Result;
   parallelReduce(
       "findMaxVertCFL", {Mesh->NCellsOwned * NVert},
       KOKKOS_LAMBDA(int I, MaxLocValue &Accum) {
          const int ICell = I / NVert;
          const int K     = I - ICell * NVert;
          if (K > LocMinLayerCell(ICell) && K <= LocMaxLayerCell(ICell)) {
             const Real CFL = vertCFLNumber(
                 VertVel(ICell, K), Thick(ICell, K - 1), Thick(ICell, K), Dt);
             if (CFL > Accum.val) {
                Accum.val = CFL;
                Accum.loc = I;
             }
          }
       },
       MaxLocReducer(Result));

   return toLocalMax(Result);
}

// The global maximum of a CFL number and the task that owns it
struct GlobalCFLMax {
   double Value;
   int Owner;
};

// Finds the global maxima of the two CFL numbers with one allreduce. Ties go
// to the lowest task, as MPI_MAXLOC specifies.
void reduceCFLMaxima(const LocalCFLMax &Horz, const LocalCFLMax &Vert,
                     GlobalCFLMax &HorzGlobal, GlobalCFLMax &VertGlobal) {
   const MachEnv *Env = MachEnv::getDefault();
   const int MyTask   = Env->getMyTask();

   struct {
      double Value;
      int Task;
   } Pairs[2] = {{static_cast<double>(Horz.Value), MyTask},
                 {static_cast<double>(Vert.Value), MyTask}};
   MPI_Allreduce(MPI_IN_PLACE, Pairs, 2, MPI_DOUBLE_INT, MPI_MAXLOC,
                 Env->getComm());

   HorzGlobal = {Pairs[0].Value, Pairs[0].Task};
   VertGlobal = {Pairs[1].Value, Pairs[1].Task};
}

// Broadcasts the location of a global maximum from the task that owns it.
// OnEdges says whether the flattened index is over edges (horizontal) or
// cells (vertical).
CFLMax locateCFLMax(const GlobalCFLMax &Global, const LocalCFLMax &Local,
                    const I4 NVert, const bool OnEdges, const HorzMesh *Mesh) {
   CFLMax Max;
   if (Global.Value < 0) {
      return Max; // no active points anywhere
   }
   Max.Value = static_cast<Real>(Global.Value);

   const MachEnv *Env = MachEnv::getDefault();
   double Info[4]     = {0, 0, 0, 0};
   if (Env->getMyTask() == Global.Owner) {
      const I4 Entity       = Local.FlatIdx / NVert;
      const Decomp *DefDcmp = Decomp::getDefault();
      Info[0] = OnEdges ? DefDcmp->EdgeIDH(Entity) : DefDcmp->CellIDH(Entity);
      Info[1] = Local.FlatIdx - Entity * NVert;
      const Real RadToDeg = 180._Real / Pi;
      if (Mesh->OnSphere) {
         Info[2] = RadToDeg *
                   (OnEdges ? Mesh->LonEdgeH(Entity) : Mesh->LonCellH(Entity));
         Info[3] = RadToDeg *
                   (OnEdges ? Mesh->LatEdgeH(Entity) : Mesh->LatCellH(Entity));
      } else {
         Info[2] = OnEdges ? Mesh->XEdgeH(Entity) : Mesh->XCellH(Entity);
         Info[3] = OnEdges ? Mesh->YEdgeH(Entity) : Mesh->YCellH(Entity);
      }
   }
   MPI_Bcast(Info, 4, MPI_DOUBLE, Global.Owner, Env->getComm());

   Max.GlobalID  = static_cast<I4>(Info[0]);
   Max.VertIndex = static_cast<I4>(Info[1]);
   Max.LonOrX    = static_cast<Real>(Info[2]);
   Max.LatOrY    = static_cast<Real>(Info[3]);
   return Max;
}

// Logs a warning that a CFL number exceeds its threshold
void warnCFLMax(const std::string &Kind, const std::string &OptionName,
                const R8 Threshold, const CFLMax &Max,
                const std::string &EntityName, const std::string &VertName,
                const HorzMesh *Mesh, const R8 Dt) {
   const std::string Where =
       Mesh->OnSphere
           ? fmt::format("lon {:.3f}, lat {:.3f}", Max.LonOrX, Max.LatOrY)
           : fmt::format("x {:.6g} m, y {:.6g} m", Max.LonOrX, Max.LatOrY);
   LOG_WARN("StateValidation: {} CFL number {:.4g} exceeds {} {} at {} {}, "
            "{} {} ({}), with time step {} s",
            Kind, Max.Value, OptionName, Threshold, EntityName, Max.GlobalID,
            VertName, Max.VertIndex, Where, Dt);
}

} // namespace

//------------------------------------------------------------------------------
/// Find the largest horizontal and vertical CFL numbers and where they occur
CFLMaxima findMaxCFLNumbers(const OceanState *State, const HorzMesh *Mesh,
                            const VertAdv *VAdv, const VertCoord *VCoord,
                            I4 TimeLevel, const TimeInterval &TimeStep) {
   R8 Dt;
   TimeStep.get(Dt, TimeUnits::Seconds);

   const LocalCFLMax HorzLocal =
       findLocalMaxHorzCFL(State->getNormalVelocity(TimeLevel), Mesh, VCoord,
                           static_cast<Real>(Dt));
   const LocalCFLMax VertLocal = findLocalMaxVertCFL(
       VAdv->TotalVerticalPseudoVelocity, State->getPseudoThickness(TimeLevel),
       Mesh, VCoord, static_cast<Real>(Dt));

   GlobalCFLMax HorzGlobal, VertGlobal;
   reduceCFLMaxima(HorzLocal, VertLocal, HorzGlobal, VertGlobal);

   CFLMaxima Maxima;
   Maxima.Horz = locateCFLMax(HorzGlobal, HorzLocal, VCoord->NVertLayers,
                              /*OnEdges=*/true, Mesh);
   Maxima.Vert = locateCFLMax(VertGlobal, VertLocal, VCoord->NVertLayersP1,
                              /*OnEdges=*/false, Mesh);
   return Maxima;
}

//------------------------------------------------------------------------------
// Warn when the largest horizontal or vertical CFL number exceeds its
// threshold. A check whose threshold is zero or less is skipped. The location
// is broadcast only for a number that exceeds its threshold, so a run within
// its limits pays for two reductions and one small allreduce per call.
static void warnOnCFLNumbers(const OceanState *State, const VertCoord *VCoord,
                             I4 TimeLevel, const TimeInterval &TimeStep,
                             const ValidationOptions &Options) {
   const bool CheckHorz = Options.HorzCFLWarnThreshold > 0;
   const bool CheckVert = Options.VertCFLWarnThreshold > 0;
   if (!CheckHorz && !CheckVert) {
      return;
   }

   const HorzMesh *Mesh = HorzMesh::getDefault();
   const VertAdv *VAdv  = VertAdv::getDefault();
   if (!Mesh || !VAdv) {
      return;
   }

   R8 Dt;
   TimeStep.get(Dt, TimeUnits::Seconds);

   LocalCFLMax HorzLocal, VertLocal;
   if (CheckHorz) {
      HorzLocal = findLocalMaxHorzCFL(State->getNormalVelocity(TimeLevel), Mesh,
                                      VCoord, static_cast<Real>(Dt));
   }
   if (CheckVert) {
      VertLocal = findLocalMaxVertCFL(VAdv->TotalVerticalPseudoVelocity,
                                      State->getPseudoThickness(TimeLevel),
                                      Mesh, VCoord, static_cast<Real>(Dt));
   }

   GlobalCFLMax HorzGlobal, VertGlobal;
   reduceCFLMaxima(HorzLocal, VertLocal, HorzGlobal, VertGlobal);

   // Every task has the same global values, so all take the same branches
   // into the collective locateCFLMax
   if (CheckHorz && HorzGlobal.Value > Options.HorzCFLWarnThreshold) {
      const CFLMax Max =
          locateCFLMax(HorzGlobal, HorzLocal, VCoord->NVertLayers, true, Mesh);
      warnCFLMax("horizontal", "HorzCFLWarnThreshold",
                 Options.HorzCFLWarnThreshold, Max, "edge", "layer", Mesh, Dt);
   }
   if (CheckVert && VertGlobal.Value > Options.VertCFLWarnThreshold) {
      const CFLMax Max = locateCFLMax(VertGlobal, VertLocal,
                                      VCoord->NVertLayersP1, false, Mesh);
      warnCFLMax("vertical", "VertCFLWarnThreshold",
                 Options.VertCFLWarnThreshold, Max, "cell", "interface", Mesh,
                 Dt);
   }
}

//------------------------------------------------------------------------------
/// Validate ocean state fields for NaN and out-of-bounds conditions.
/// Only active cells (where CellMask > 0) are checked.
/// Aborts via Error::abort on failure.
void validateOceanState(const OceanState *State, const AuxiliaryState *AuxState,
                        const VertCoord *VCoord, I4 TimeLevel,
                        const TimeInterval &TimeStep) {

   auto [NaNs, OOBs] = checkOceanState(State, AuxState, VCoord, TimeLevel);
   static const auto AbortConfig = getValidationOptions();
   bool abort                    = false;

   if (NaNs > 0 && AbortConfig.AbortOnNan) {
      abort = true;
   }
   if (OOBs > 0 && AbortConfig.AbortOnOOB) {
      abort = true;
   }
   if (abort) {
      abortWithMessage(
          "StateValidation: Ocean state validation aborting with " +
          std::to_string(NaNs) + " NaNs and " + std::to_string(OOBs) +
          " OOBs." + "See critical messages above for details.");
   } else if ((NaNs + OOBs) > 0) {
      // Only report the flags that are actually suppressing an abort, i.e.
      // those corresponding to the issues that were detected
      std::string Flags;
      if (NaNs > 0) {
         Flags = "AbortOnNan is false";
      }
      if (OOBs > 0) {
         if (!Flags.empty())
            Flags += " and ";
         Flags += "AbortOnOOB is false";
      }
      LOG_CRITICAL("StateValidation: Ocean state validation failed with {} "
                   "NaNs and {} OOBs. {}; continuing after logging.",
                   NaNs, OOBs, Flags);
   }

   Eos *EosInstance = Eos::getInstance();
   if (EosInstance) {
      const I8 NNegSalinity = globalSum(EosInstance->NNegSalinity,
                                        MachEnv::getDefault()->getComm());
      if (NNegSalinity > 0) {
         LOG_WARN("StateValidation: {} negative salinity value(s) seen by "
                  "the EOS during this time step (summed over all stages "
                  "and calls)",
                  NNegSalinity);
      }
      EosInstance->NNegSalinity = 0;
   }

   warnOnCFLNumbers(State, VCoord, TimeLevel, TimeStep, AbortConfig);
}

} // namespace OMEGA

//===----------------------------------------------------------------------===//
