#ifndef OMEGA_AUXSTATE_H
#define OMEGA_AUXSTATE_H

#include "Config.h"
#include "DataTypes.h"
#include "Halo.h"
#include "HorzMesh.h"
#include "OceanState.h"
#include "TimeMgr.h"
#include "Tracers.h"
#include "VertAdv.h"
#include "VertCoord.h"
#include "auxiliaryVars/KineticAuxVars.h"
#include "auxiliaryVars/MixedLayerAuxVars.h"
#include "auxiliaryVars/PseudoThicknessAuxVars.h"
#include "auxiliaryVars/SurfTracerRestAuxVars.h"
#include "auxiliaryVars/TracerAuxVars.h"
#include "auxiliaryVars/TransportAuxVars.h"
#include "auxiliaryVars/VelocityDel2AuxVars.h"
#include "auxiliaryVars/VelocityReconAuxVars.h"
#include "auxiliaryVars/VorticityAuxVars.h"

#include <memory>
#include <string>

namespace OMEGA {

/// A class for the ocean auxiliary variables.
/// The AuxiliaryState class groups together all of the
/// model auxiliary variables. It handles IO and contains methods that
/// compute the variables over a mesh.

class AuxiliaryState {
 public:
   // Member variables

   // Names of the auxiliary state and its FieldGroup
   std::string Name;
   std::string GroupName;

   // Auxiliary variables
   KineticAuxVars KineticAux;
   PseudoThicknessAuxVars PseudoThicknessAux;
   TracerAuxVars TracerAux;
   VorticityAuxVars VorticityAux;
   VelocityDel2AuxVars VelocityDel2Aux;
   SurfTracerRestAuxVars SurfTracerRestAux;
   TransportAuxVars TransportAux;
   MixedLayerAuxVars MixedLayerAux;
   VelocityReconAuxVars VelocityReconAux;

   ~AuxiliaryState();

   // Methods

   // Initialize the default auxiliary state
   static void init();

   // Create a non-default auxiliary state
   static AuxiliaryState *create(const std::string &Name, const HorzMesh *Mesh,
                                 Halo *MeshHalo, VertCoord *VCoord,
                                 VertAdv *VAdv, int NTracers,
                                 TimeInterval TimeStep);

   /// Get the default auxiliary state
   static AuxiliaryState *getDefault();

   /// Get auxiliary state by name
   static AuxiliaryState *get(const std::string &Name);

   /// Remove auxiliary state by name
   static void erase(const std::string &Name);

   /// Remove all auxiliary states
   static void clear();

   /// Read and set config options
   void readConfigOptions(Config *OmegaConfig);

   /// Exchange halo
   void exchangeHalo();

   // Compute all auxiliary variables needed for pseudo-thickness equation
   void computePseudoThicknessAux(const OceanState *State,
                                  const Array3DReal &TracerArray,
                                  int ThickTimeLevel, int VelTimeLevel,
                                  const TimeInterval ProjDt) const;

   // Compute auxiliary variables for vertical dynamics
   void computeMomVertAux(const OceanState *State,
                          const Array3DReal &TracerArray,
                          int ThickTimeLevel) const;

   // Compute transport velocity for pseudo-thickness and tracers
   void computeTransportVelocity(
       const OceanState *State, int VelTimeLevel,
       const Array2DReal &TransportVelocityAdd = Array2DReal()) const;

   // Compute all auxiliary variables needed for momentum equation
   void computeMomAux(const OceanState *State, const Array3DReal &TracerArray,
                      int ThickTimeLevel, int VelTimeLevel,
                      const TimeInterval ProjDt) const;

   // Compute all auxiliary variables needed for tracer equation
   void computeTracerAux(const OceanState *State,
                         const Array3DReal &TracerArray, int ThickTimeLevel,
                         int VelTimeLevel, const TimeInterval ProjDt) const;

   // Compute the diagnostic zonal and meridional velocity components at
   // cell centers. Unlike the auxiliary variables above, nothing in the
   // Omega equations uses these, so they are computed once per time step
   // rather than once per time stepper stage, and only if some IO stream
   // asks for them. Not const because the answer to that question is
   // resolved on the first call and cached.
   void computeVelocityRecon(const OceanState *State, int VelTimeLevel);

   /// Compute all auxiliary variables based on an ocean state at a given time
   /// level
   void computeAll(const OceanState *State, const Array3DReal &TracerArray,
                   int ThickTimeLevel, int VelTimeLevel,
                   const TimeInterval ProjDt) const;
   void computeAll(const OceanState *State, const Array3DReal &TracerArray,
                   int TimeLevel, const TimeInterval ProjDt) const;

   /// Compute auxiliary variables needed for thickness and tracer tendencies.
   void computePseudoThicknessTracerAux(
       const OceanState *State, const Array3DReal &TracerArray,
       int ThickTimeLevel, int VelTimeLevel, const TimeInterval ProjDt,
       const Array2DReal &TransportVelocityAdd = Array2DReal()) const;

 private:
   AuxiliaryState(const std::string &Name, const HorzMesh *Mesh, Halo *MeshHalo,
                  VertCoord *VCoord, VertAdv *VAdv, int NTracers,
                  TimeInterval TimeStep);

   AuxiliaryState(const AuxiliaryState &) = delete;
   AuxiliaryState(AuxiliaryState &&)      = delete;

   const HorzMesh *Mesh;
   Halo *MeshHalo;
   VertCoord *VCoord;
   VertAdv *VAdv;
   TimeInterval TimeStep;

   /// Whether any IO stream asks for the reconstructed velocity
   /// components, resolved on the first call to computeVelocityRecon.
   /// This cannot be answered when the auxiliary state is constructed,
   /// since the streams are validated only after all Fields are defined.
   bool VelocityReconRequested = false;
   bool VelocityReconResolved  = false;

   static AuxiliaryState *DefaultAuxState;
   static std::map<std::string, std::unique_ptr<AuxiliaryState>> AllAuxStates;
};

} // namespace OMEGA
#endif
