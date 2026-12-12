= Fields and boundary conditions

== Creating a field

A field holds known values on every item of a mesh. It is made from an expression without unknown, and the type of the parameter of the lambda gives the type of the field.

```cpp
CellField diffusivity =
    makeField(mesh, [](const CellRef &j) { return 1 + 2 * position(j, 0); });

BoundFaceField boundary =
    makeField(mesh, [](const BoundFaceRef &b) { return position(b, 1); });

// 2 rows per node
NodeField velocity = makeField(mesh, [](const NodeRef &r) {
  return matrix({{position(r, 0)}, {1}});
});
```

There is also `FaceField`, for a lambda that takes a `FaceRef`. `makeField` is a shortcut for:

```cpp
MeshArithmetic expression(2, [](const CellRef &j) { return volume(j); });
CellField volumes = Assembler(expression).compute<ItemId::cell>(mesh);
```

== Using a field

In an equation or in another field, `field(j)` is a scalar if the field has a single row, and a column vector otherwise. `field(j, r)` is always the scalar of row `r`.

```cpp
CellField reaction =
    makeField(mesh, [](const CellRef &j) { return 1 + position(j, 0); });

MeshArithmetic system(2, 1, [&](const CellUnknown &u, const CellRef &j) {
  return reaction(j) * u(j) - 1;
});
```

Outside of an equation, `field(id, row)` reads or writes the actual value. Values that cannot be written as an expression are set this way:

```cpp
CellField source(mesh.topology.numCells(), 1); // 1 row, filled with 0
source(CellId{0}, 0) = 5;
```

Copies of a field share the same values, and so do the equations that use it: a value changed before calling `assemble` is taken into account.

== Dirichlet condition

The value of $u$ is imposed on the boundary. Give a `BoundFaceField` to `grad`:

```cpp
BoundFaceField boundary =
    makeField(mesh, [](const BoundFaceRef &b) { return position(b, 0); });

MeshArithmetic system(2, 1, [&](const CellUnknown &u, const CellRef &j) {
  return div(j, [&](const FaceRef &f) { return grad(u, j, f, boundary); });
});
```

The condition is given per boundary _face_ and not per cell, since a cell in a corner has several faces on the boundary. The value is the one at the center of the face.

== Neumann condition

The derivative $partial u \/ partial n$ along the outward normal is imposed. Wrap the field in `Neumann`:

```cpp
Neumann insulated{
    makeField(mesh, [](const BoundFaceRef &) { return scalar(0); })};

MeshArithmetic system(2, 1, [&](const CellUnknown &u, const CellRef &j) {
  return u(j) - 1 -
         div(j, [&](const FaceRef &f) { return grad(u, j, f, insulated); });
});
```

It is positive when $u$ increases towards the outside.

*With Neumann conditions everywhere, the laplacian alone is singular*: $u$ is only known up to a constant, and this is not detected. The equation needs another term in $u$, like above, or a Dirichlet condition somewhere.

For both conditions, a field with one row applies to every row of $u$. Otherwise, it needs as many rows as $u$.

== Mixing both

Use a field that is 1 on the Dirichlet faces and 0 on the others. There is no comparison in the expressions, so it is filled by hand:

```cpp
const size_t amount = mesh.topology.numBoundaryFaces();
BoundFaceField isDirichlet(amount, 1);
for (BoundFaceId b = 0; b < amount; b++) {
  FaceId face = mesh.topology.getBoundFaceToFace()[b];
  // Dirichlet on the left side
  isDirichlet(b, 0) = mesh.faceBarycenters()(face, 0) < 1e-10 ? 1 : 0;
}

BoundFaceField value =
    makeField(mesh, [](const BoundFaceRef &) { return scalar(2); });
Neumann derivative{
    makeField(mesh, [](const BoundFaceRef &) { return scalar(0); })};

MeshArithmetic system(2, 1, [&](const CellUnknown &u, const CellRef &j) {
  return div(j, [&](const FaceRef &f) {
    auto neumann = grad(u, j, f, derivative);
    auto dirichlet = grad(u, j, f, value);
    return neumann + onBoundary(f, isDirichlet) * (dirichlet - neumann);
  });
});
```

Inside of the mesh `onBoundary` is 0, and both gradients are the same anyway.
