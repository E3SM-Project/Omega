(omega-dev-horz-mesh)=

## Horizontal Mesh

The Omega horizontal mesh uses the [MPAS Mesh
Specification](https://mpas-dev.github.io/files/documents/MPAS-MeshSpec.pdf).
A mesh object is created by the `init` method, which assumes that `Decomp` has
already been initialized.
```c++
OMEGA::Decomp::init();
OMEGA::HorzMesh::init(ModelClock);
```
The model clock should be the ocean model clock and is required by the IOStream
routines that read the HorzMesh variables from the input stream
[HorzMeshIn](#omega-user-horz-mesh).
The constructor replicates the subdomain mesh cell/edge/vertex counts and
connectivity information from Decomp so this information can be passed among the
computational routines, alongside the other local mesh information.  It then
reads most of the remaining mesh variables (coordinates, lengths, areas)
from the input HorzMeshIn IOStream. A few variables, like masks and operator
scaling are computed internally; the mesh scaling is relative to
the global median cell width, which is computed during initialization.
On spherical meshes, the Coriolis parameter (`FCell`, `FEdge` and `FVertex`)
is also computed internally by `computeCoriolis` as $2 \Omega \sin\phi$, where
$\Omega$ is the Earth's rotation rate (`Omega` in `GlobalConstants.h`) and
$\phi$ is the latitude, including in halos. These fields are added to the
HorzMeshIn group only on planar meshes, which read them from the mesh file.
After reading, the init routine fills all
halos and synchronizes the host and device copies of the mesh variables.
The global mesh attributes read from the file are stored as metadata of a
metadata-only field (`HorzMeshMeta`, with the mesh name appended for meshes
other than the default) associated with each mesh field (see
`Field::setGlobalMetaField`), so that any file containing a mesh field carries
the attributes needed to read it back in as a mesh.
The connectivity, counts and global IDs are also fields in the `HorzMeshIn`
group, so a file written with the mesh fields is a valid MPAS mesh. Decomp has
already read the connectivity and converted it to zero-based local indices, so
these fields are marked write-only (see `Field::setWriteOnly`) and are not read
with the other mesh fields. Instead, `defineConnectivityFields` attaches them,
without copying, to the global IDs of each cell, edge and vertex, the counts,
and copies of the connectivity that Decomp keeps with global IDs (the `*GlobH`
arrays), which hold the one-based global IDs of the MPAS mesh specification (0
for a missing neighbor). The local arrays cannot be used for this, since they
lose the IDs of neighbors outside a task's owned and halo entries (for example,
edges across a land cell from a boundary edge in `EdgesOnEdge`).
These fields are only needed for output, so HorzMesh defines them only if a
write stream lists `HorzMeshIn` (with the mesh name appended for meshes other
than the default) or one of the connectivity fields in its contents (see
`IOStream::isInWriteStream`). Otherwise, it calls
`Decomp::freeGlobalConnectivity` to free the `*GlobH` arrays. A stream that
writes the connectivity must therefore be defined before the mesh is created,
as streams from the model configuration are.
These tasks are organized into several private methods. Eventually,
dependent mesh variables will be computed from the minimum set of required mesh
information.

After initialization, the default mesh object can be retrieved via:
```
OMEGA::HorzMesh *HMesh = OMEGA::HorzMesh::getDefault();
```
Once this retrieval has been performed, public member variables can be accessed
using:
```
OMEGA::I4 NCellsOwned = HMesh->NCellsOwned;
OMEGA::Array1DR8 AreaCell = HMesh->AreaCell;
```

The HorzMesh is meant to be a container that allows the mesh information to be
passed to the PDE solver routines:
```
void computeFluxTendency(OMEGA::HorzMesh *HMesh, ...) {
OMEGA::parallelFor({HMesh->NCellsOwned,HMesh->MaxEdges},
                      KOKKOS_LAMBDA (int Cell, int Edge) {
  if (Edge < HMesh->NEdgesOnCell(Cell)) {
      Var(Cell) = Var(Cell) + Flux(Cell,Edge);
  }
}
```

`MaxEdges` is read from the mesh file and is therefore only known at run time.
Kernels that need a fixed-size per-thread array indexed by edge should size it
with the compile-time bound instead:
```
OMEGA::Real Weights[OMEGA::HorzMesh::MaxEdgesBound];
```
`MaxEdgesBound` is a single shared upper bound on `MaxEdges`; meshes exceeding
it are rejected. Do not introduce a local copy of this limit.

For member variables that are host arrays, variable names are appended with an
`H`.  Array variable names not ending in `H` are device arrays.

The device arrays are deallocated by the `HorzMesh::clear()` method, which is
necessary before calling `Kokkos::finalize`. Because Field and IOStream also
have references to HorzMesh variables, the `IOStream::clear()` and
`Field::clear()` should also be called to ensure all device arrays are removed.
