(omega-dev-state-validation)=

# State Validation

State validation (`src/ocn/StateValidation.{h,cpp}`) checks the ocean state at
the end of every time step. `TimeStepper::prepareNextStep` calls
`validateOceanState` after computing the auxiliary state, so the checks see
the same auxiliary variables (in particular `TotalVerticalPseudoVelocity`) as
the first stage of the next step and as any analysis computed after the step.
The options are described in the
[User's Guide](#omega-user-state-validation), and the design in the
[design document](#omega-design-state-validation).

## Functions

- `checkOceanState(State, AuxState, VCoord, TimeLevel)` counts NaNs and
  out-of-bounds values in active cells and returns the two counts without
  aborting, for use in tests.
- `findMaxCFLNumbers(State, Mesh, VAdv, VCoord, TimeLevel, TimeStep)` returns
  a `CFLMaxima` with the largest horizontal and vertical CFL numbers over the
  whole domain, each a `CFLMax` with its value, the 1-based global ID of its
  edge or cell, its layer or interface index, and its longitude and latitude
  in degrees (x and y in meters on a planar mesh). It is collective, and every
  task gets the same result.
- `validateOceanState(State, AuxState, VCoord, TimeLevel, TimeStep)` calls
  `checkOceanState` and aborts or logs according to `AbortOnNan` and
  `AbortOnOOB`, reports negative salinities seen by the equation of state,
  and then warns about CFL numbers above `HorzCFLWarnThreshold` or
  `VertCFLWarnThreshold`.

## CFL numbers

The pointwise formulas are inline functions in `ocn/CFLNumber.h`,
`horzCFLNumber` and `vertCFLNumber`, shared with the
[CFL number analysis operators](#omega-dev-analysis-cfl) so that the warnings
and the output fields use the same definitions.

Each task finds its own largest value of each number with a
`Kokkos::MaxLoc` reduction over a flattened (entity, vertical index) range of
owned edges or cells. A single `MPI_Allreduce` with `MPI_MAXLOC` over both
numbers then gives every task the global maxima and the tasks that own them.
Only when a number is above its threshold does the owning task broadcast its
location, so a run within its limits pays for two device reductions and one
small allreduce per step. A check whose threshold is zero or less is skipped,
and if both are, so is the allreduce.

## Testing

`StateValidationTest` (`test/ocn/StateValidationTest.cpp`) injects NaNs and
out-of-bounds values into each checked field and checks that
`checkOceanState` finds them. For the CFL numbers it puts a spike in the
normal velocity and in the total vertical pseudo-velocity on task 0, checks
the value and location `findMaxCFLNumbers` reports for each, and then calls
`validateOceanState` with a time step long enough that both warnings fire.
