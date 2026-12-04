(omega-user-state-validation)=

# State Validation

At the end of every time step, Omega checks the ocean state for problems that
would otherwise show up later, or only as a crash. The checks are configured
under `State: Validation`:

```yaml
Omega:
  State:
    Validation:
      AbortOnOOB: false
      AbortOnNan: true
      HorzCFLWarnThreshold: 1.0
      VertCFLWarnThreshold: 1.0
```

## NaNs and out-of-bounds values

The pseudo-thickness, the cell kinetic energy, and the temperature and
salinity tracers are checked for NaNs and for values outside a valid range in
active cells. Any found are reported at critical level in the log.

- **AbortOnNan** (default `true`): abort the run if a NaN is found.
- **AbortOnOOB** (default `false`): abort the run if an out-of-bounds value is
  found.

## CFL numbers

The largest horizontal and vertical advective CFL numbers over the domain are
found every step, with the definitions of `HorzCFLNumber` and `VertCFLNumber`
in the [Analysis](#omega-user-analysis-cfl) section of the User's Guide. When
one is above its threshold, a warning is written to the log with its value,
where it occurs (the global edge or cell ID, the layer or interface index, and
the longitude and latitude, or x and y on a planar mesh) and the time step:

```
StateValidation: vertical CFL number 1.83 exceeds VertCFLWarnThreshold 1 at cell 1234, interface 12 (x 4.5e+04 m, y 1.2e+05 m), with time step 90 s
```

A warning is written for every step above the threshold, so a run that is
approaching an advective instability says so before it fails.

- **HorzCFLWarnThreshold** (default `1.0`): warn when the largest horizontal
  CFL number is above this value. Zero or less turns the check off.
- **VertCFLWarnThreshold** (default `1.0`): the same for the vertical CFL
  number.

The checks only warn; they never stop the run. To follow the CFL numbers over
a run, write their global maxima with the
[GlobalStats](#omega-user-analysis-cfl) analysis group.
