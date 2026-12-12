= Exporting the results

`MeshExporter` saves a mesh and its fields in a `.vtu` file, a format of VTK that can be opened with ParaView.

```cpp
CellField pressure =
    makeField(mesh, [](const CellRef &j) { return position(j, 0); });
NodeField height =
    makeField(mesh, [](const NodeRef &r) { return position(r, 1); });

MeshExporter exporter(mesh);
exporter.appendField(pressure, "pressure");
exporter.appendField(height, "height");
exporter.save("result.vtu");
```

- The name is optional: without it, the fields are called `field0`, `field1`... in order of addition.
- Each row of a field is a component of the saved array.
- The values are copied by `appendField`. Changing the field afterwards does not change the file.
- What is computed by the mesh can also be exported: `exporter.appendField(mesh.cellVolumes(), "volume")`.

== Exporting a solution

`solve` returns the values of every row of the first cell, then of the second one, and so on. Give them to a `CellField` with the amount of rows of the unknown:

```cpp
MeshArithmetic system(2, 2, [](const CellUnknown &u, const CellRef &j) {
  return u(j) - matrix({{position(j, 0)}, {position(j, 1)}});
});
CellField solution(solve(Assembler(system).assemble(mesh)), 2);

MeshExporter exporter(mesh);
exporter.appendField(solution, "u");
exporter.save("solution.vtu");
```

== Exporting an evolution in time

`TimeSeriesExporter` groups several exports in a `.pvd` file, that ParaView opens as an animation:

```cpp
TimeSeriesExporter series("evolution.pvd");
for (double time : {0., 0.5, 1.}) {
  CellField wave = makeField(
      mesh, [&](const CellRef &j) { return sin(position(j, 0) - time); });
  MeshExporter exporter(mesh);
  exporter.appendField(wave, "wave");
  series.save(exporter, time);
}
```

The values are in the folder of the same name (`evolution/0000.vtu`...), which must stay next to the `.pvd` file. The time must increase, otherwise an `std::invalid_argument` is thrown.

== What can be exported

#table(
  columns: 2,
  [*Field*], [*In the file*],
  [`CellField`], [cell data],
  [`NodeField`], [point data],
  [`FaceField`, `BoundFaceField`], [does not compile: the format has no place for them],
)

The cells are saved as lines in 1D, as polygons in 2D and as polyhedra in 3D.

`appendField` throws an `std::invalid_argument` if the field does not have the size of the mesh, or if its name is already used. `save` throws one if the extension is not `.vtu`, and an `std::runtime_error` if the file cannot be written.
