= Mesh considerations

An *Item* is one of
- Cell
- Face
- Node

Later on, when dealing with 3d, edge will be included. it is not yet available.

A mesh is merely a combination of a Topology and a Geometry.

The Geometry describes the node coordinates.

The Topology deals with ID only and links Item between them to create new Items.

In essence, the geometry handles floating point numbere while the topology handles IDs in a Mesh. This might be the most straight-forward and visual approach for a beginner. The Mesh class is responsible for creating any subsequent fields relying on the Topology *AND* Geometry (such as volume of the cell, area of the faces etc...).

= Mesh ordering

Faces of a cell (and later on edges of a face) *must* be ordered in a clockwise order. However, since one face can be shared by two cells, the node ordering might not be in the right order for one of the two cells. Therefore, the nodes of a face *must* be in the clockwise order of the cell with the _least_ identifier.

= Improvements and ideas

- Generate a templated by the stride fixed csr list (which could reduce memory usage for meshes with single type of element)
