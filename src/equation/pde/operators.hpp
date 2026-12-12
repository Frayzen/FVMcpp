#pragma once

#include "equation/ast/ast_field.hpp"
#include "equation/ast/ast_mesh.hpp"
#include "equation/ast/ast_sum.hpp"
#include "equation/ast/ast_unknown.hpp"

/*
 * Divergence on the cell j of a flux given on each of its faces:
 *
 *   div(F)_j = 1 / volume(j) * sum_f F(f) * normal(j, f)
 *
 * The flux is a (rows x dimension) matrix, the result is a (rows x 1) vector.
 */
template <SumBody<ItemId::face> Flux>
ASTPtr div(const CellRef &j, Flux &&flux) {
  return sumFaces(j, [&](const FaceRef &f) { return flux(f) * normal(j, f); }) /
         volume(j);
}

// Outward normal of the face f of the cell j of length 1, as a (1 x dimension)
// row
inline ASTPtr unitNormalRow(const CellRef &j, const FaceRef &f) {
  auto res = std::make_shared<ASTMatrix>(j.dimension(), 1);
  for (size_t d = 0; d < j.dimension(); d++)
    res->getChildren().push_back(normal(j, f, d) / volume(f));
  return res;
}

/*
 * Gradient of u on the face f of the cell j, as a (rows x dimension) matrix.
 * Only its component along the normal is approximated:
 *
 *   grad(u)_f = (u_other - u_j) / distance * unit normal
 *
 * where u_other is the value of u in the cell across f or, if f is on the
 * boundary, the value given by `boundary` on it (Dirichlet condition). A
 * boundary with a single row applies to every row of u.
 *
 * The laplacian of u is
 *   div(j, [&](const FaceRef &f) { return grad(u, j, f, boundary); })
 */
inline ASTPtr grad(const CellUnknown &u, const CellRef &j, const FaceRef &f,
                   const BoundFaceField &boundary) {
  // Only one of them is not 0
  ASTPtr other =
      acrossFace(j, f, [&](const CellRef &k) { return u(k); }) +
      onBoundary(f, [&](const BoundFaceRef &b) { return boundary(b); });
  return (other - u(j)) * unitNormalRow(j, f) / distanceAcross(j, f);
}

/*
 * Neumann condition: the derivative of u along the outward normal, given on
 * each boundary face. It is positive when u increases towards the outside, and
 * 0 for an insulated boundary.
 *
 * This is a type of its own since nothing else distinguishes these values from
 * the ones of a Dirichlet condition.
 */
struct Neumann {
  BoundFaceField derivative;
};

/*
 * Same gradient, but with a Neumann condition on the boundary. There, it does
 * not depend on u:
 *
 *   grad(u)_f = derivative * unit normal
 *
 * With only Neumann conditions, the laplacian of u is singular: u is only known
 * up to a constant. To mix both conditions, with a field isDirichlet that is 1
 * on the Dirichlet faces and 0 on the Neumann ones:
 *
 *   auto neumannGrad = grad(u, j, f, Neumann{derivative});
 *   auto dirichletGrad = grad(u, j, f, boundary);
 *   return neumannGrad + onBoundary(f, isDirichlet) *
 *                            (dirichletGrad - neumannGrad);
 */
inline ASTPtr grad(const CellUnknown &u, const CellRef &j, const FaceRef &f,
                   const Neumann &boundary) {
  // Only one of them is not 0
  ASTPtr derivative =
      acrossFace(j, f, [&](const CellRef &k) { return u(k) - u(j); }) /
          distanceAcross(j, f) +
      onBoundary(f, boundary.derivative);
  return derivative * unitNormalRow(j, f);
}
