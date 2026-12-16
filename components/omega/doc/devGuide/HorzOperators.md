(omega-dev-horz-operators)=

# Horizontal Operators

The TRiSK scheme horizontal operators are implemented in C++ as functors, which
are classes that can be called with input arguments in the same way as functions
can. However, in contrast to plain functions, functors can contain internal
state. In the case of Omega operators they contain shallow copies of various
`HorzMesh` arrays that are needed to compute the operator, but are not strictly
inputs of the operator.

Operators are constructed from an instance of the `HorzMesh` class, for example
```c++
    auto mesh = OMEGA::HorzMesh::getDefault();
    DivergenceOnCell DivOnCell(mesh);
```
which sets up the previously mentioned internal state.

Each Omega operator provides a C++ call operator that computes its value for a
mesh element across its active vertical layers. It takes the element index and
operator-specific input arrays; the output array is updated with the computed
values. Operators are typically created outside a parallel region and used in
an outer loop over mesh elements, with the operator handling the inner layer
loop:
```c++
    auto mesh = OMEGA::HorzMesh::getDefault();
    auto vcoord = OMEGA::VertCoord::getDefault();
    OMEGA::DivergenceOnCell DivOnCell(mesh, vcoord);
    OMEGA::parallelForOuter(
        "divergence", {mesh->NCellsOwned},
        KOKKOS_LAMBDA(int ICell, const OMEGA::TeamMember &Team) {
           DivOnCell(Team, DivVec, ICell, Vec);
        });
```

Currently, the following operators are implemented:
- `DivergenceOnCell`
- `GradientOnEdge`
- `CurlOnVertex`
- `TangentialReconOnEdge`
- `VectorReconOnCell`

`VectorReconOnCell` differs from the others in that it depends on
least-squares stencil and weight arrays (`NEdgesReconOnCell`,
`ReconStencilCell` and `ReconWeightsCell`) that are precomputed as a mesh
preprocessing step rather than by Omega. Constructing the operator on a
mesh whose file did not supply them (`HorzMesh::HasVectorRecon` is false)
is an error. It works on both spherical and planar meshes: on a sphere it
returns the local geographic (zonal and meridional) components, and on a
plane the Cartesian x and y components. It provides a single-layer form
and a form that takes a vertical index, for reconstructing one layer of
a multi-layer field.

Some tendency terms in the Omega PDE solver could in principle be constructed
using these operators as building blocks. However, very often tendency terms
require evaluation of slightly modified operators. Moreover, there is a
potential performance cost of nesting operators within classes. Hence, the
primary motivation for introducing these classes is to provide reference
implementation of the basic TRiSK operators and for diagnostic and debugging
purposes.
