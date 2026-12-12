= Writing equations

An equation is a lambda that returns an expression which must be equal to 0. It is written once, for any cell `j`, and the assembler evaluates it on every cell of the mesh.

```cpp
MeshArithmetic system(2, 1, [](const CellUnknown &u, const CellRef &j) {
  return u(j) + 3 -
         sumCells(j, [&](const CellRef &k) { return u(k) * volume(k); });
});
```

This reads

$ u_j + 3 - sum_(k in "neighbours"(j)) u_k V_k = 0 $

The unknown can also be on the faces or the nodes: use `FaceUnknown` with `FaceRef`, or `NodeUnknown` with `NodeRef`. Sums can however only start from a cell.

== References

A `CellId` is the number of an actual cell. A `CellRef` is the letter $j$ of the equation: it stands for any cell, and has no value while the lambda runs.

#table(
  columns: 3,
  [*Reference*], [*Stands for*], [*Actual id*],
  [`CellRef`], [a cell], [`CellId`],
  [`FaceRef`], [a face], [`FaceId`],
  [`NodeRef`], [a node], [`NodeId`],
  [`BoundFaceRef`], [a face of the boundary], [`BoundFaceId`],
)

You never create a reference: you receive it from `MeshArithmetic`, `makeField` or a sum. It is only valid inside of the lambda that receives it.

== Sums

#table(
  columns: 2,
  [*Function*], [*Goes through*],
  [`sumCells(j, body)`], [the cells that share a face with the cell `j`],
  [`sumFaces(j, body)`], [the faces of the cell `j`],
  [`sumNodes(j, body)`], [the nodes of the cell `j`],
  [`acrossFace(j, f, body)`], [the cell on the other side of `f`, nothing on the boundary],
  [`onBoundary(f, body)`], [`f` as a boundary face, nothing inside of the mesh],
)

A sum over nothing is 0. The last two are therefore the way to write a condition: `acrossFace(...) + onBoundary(...)` is the first term inside of the mesh and the second one on the boundary.

Sums can be nested, and multiplied by any other factor.

== Quantities of the mesh

#table(
  columns: 2,
  [*Function*], [*Value*],
  [`volume(i)`], [volume of a cell, surface of a face, 1 for a node],
  [`position(i, d)`], [coordinate `d` of a node, or of the barycenter of a cell or face],
  [`normal(j, f, d)`], [component `d` of the outward normal of the cell `j` on the face `f`],
  [`normal(j, r, d)`], [the same on the node `r`],
  [`normal(j, f)`], [the whole normal, as a column vector],
  [`distanceAcross(j, f)`], [distance between the cells on each side of `f`, or between `j` and `f` on the boundary],
)

Normals are *not* unit vectors:
- on a face, the length is the surface of the face. Divide by `volume(f)` to get a unit normal.
- on a node, each face of the cell shares its normal equally between its nodes. In 2D, this is the sum of the normals of the 2 faces attached to the node, divided by 2.

`normal`, `distanceAcross` and `acrossFace` need a face (or node) that comes from a sum over the same cell `j`.

== Operations

- `+`, `-` and `*` between expressions and numbers, and `/` by a number or an expression. There is no unary minus: write `-1 * x`.
- `sin` and `cos`.
- `scalar(3)` turns a number into an expression. It is needed when a lambda would only return a number.

== Vectors and matrices

With several rows per item, `u(j)` is a column vector and `u(j, r)` is its row `r`. `matrix({{...}, {...}})` creates a matrix row by row, and `*` is then the matrix product.

```cpp
// u_0 + 2 u_1 - 5 = 0
//       4 u_1 - 6 = 0
MeshArithmetic system(2, 2, [](const CellUnknown &u, const CellRef &j) {
  return matrix({{1, 2}, {0, 4}}) * u(j) - matrix({{5}, {6}});
});
```

The result must be a column vector with one row per row of the unknown. A scalar that is added to or multiplied by a matrix applies to each of its coefficients.

The coefficients of `matrix` are numbers or single quantities: `normal(j, f, 0)`, `position(j, 1)`, `distanceAcross(j, f)` or `field(j, 0)`. A `volume`, an unknown or a computed expression such as `2 * position(j, 0)` does not compile there. Multiply the matrix by it or, for a known value, store it in a field first.

== Divergence and gradient

#table(
  columns: 2,
  [*Function*], [*Discretisation*],
  [`div(j, flux)`], [$1 / V_j sum_f F(f) dot n_(j f)$, where `flux` is a lambda giving the $"rows" times "dimension"$ matrix $F(f)$],
  [`grad(u, j, f, boundary)`], [$(u_k - u_j) / d_(j k) hat(n)_(j f)$, where $k$ is the cell across $f$],
)

They are regular functions written with the tools above, in `equation/pde/operators.hpp`: read them as an example to write your own scheme. An anisotropic diffusion is for instance:

```cpp
BoundFaceField boundary =
    makeField(mesh, [](const BoundFaceRef &) { return scalar(0); });

MeshArithmetic system(2, 1, [&](const CellUnknown &u, const CellRef &j) {
  auto diffusion = matrix({{10, 0}, {0, 1}});
  return div(j, [&](const FaceRef &f) {
    return grad(u, j, f, boundary) * diffusion;
  });
});
```

`grad` only approximates the component of the gradient that is along the normal. This is exact for a linear function on a cartesian grid, with a diagonal diffusion as above. It is not consistent on a mesh where the line between two cells is not orthogonal to their face, nor with a diffusion matrix that has extra-diagonal terms.

== What is rejected

Using the wrong type of reference does not compile: evaluating a `CellUnknown` on a `FaceRef`, giving a lambda that takes a `FaceRef` to `sumCells`, summing from a node, and so on.

The rest throws an `std::invalid_argument` starting with `Invalid equation:`, in debug and in release. Most of it is checked when creating the `MeshArithmetic`, the sizes of the matrices and the rows without `u` when creating the `Assembler`, and what depends on the mesh when assembling.

#table(
  columns: 2,
  [*Rejected*], [*Reason*],
  [`u(j) * u(j)`, `sin(u(j))`, `1 / u(j)`], [the system is linear],
  [a reference used outside of its lambda], [it does not stand for anything there],
  [the normal of `j` on a face of `k`], [the face may not belong to `j`],
  [matrices of incompatible sizes], [],
  [a row that does not depend on `u`], [the matrix would be singular],
  [a division by 0, a NaN or infinite number], [it would spread to the whole solution],
  [`sin`, `cos` or the inverse of a sum], [the terms of a sum are sent one by one to the matrix, the total is never known. Store it in a field first.],
  [a sum multiplied by itself], [both would share the same index. Write the sum twice.],
  [a field made on another mesh], [detected when the amount of items is different],
)

== Limitations

- Meshes can be created in 3D, but their volumes and normals are not implemented.
- Only linear and stationary equations can be written. The Euler equations are neither, so they have their own solver: see _Wind tunnel_.
