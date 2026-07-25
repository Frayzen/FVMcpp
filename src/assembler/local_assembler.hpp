#pragma once

#include "matrix/matrix_view.hpp"
#include "mesh/mesh.hpp"
#include "mesh/mesh_items/item_id.hpp"
#include "rpn_node.hpp"
#include "utils.hpp"
#include <cassert>
struct StackDescriptor {
  int offset;
  int rows;
  int cols;
  FVMLocation location;
};

class LocalSolver {
  int numFaces;
  int Dim;
  int scratch_ptr;
  StackDescriptor stack[16];
  int stack_idx;
  double *thread_scratchpad;
  Mesh &mesh;
  CellId cellId;

public:
  bool debug;
  LocalSolver(Mesh &m, CellId cellId, int dim, double *thread_scratchpad)
      : numFaces(m.topology.getCellFaces(cellId).size), Dim(dim),
        scratch_ptr(0), stack(), stack_idx(-1),
        thread_scratchpad(thread_scratchpad), mesh(m), cellId(cellId),
        debug(false) {}

  void handleVariable(const RPNNode &op) {
    (void)mesh;
    (void)cellId;
    assert(op.type == OpType::Variable);
    stack[++stack_idx] = {scratch_ptr, op.rows, op.cols, op.location};
    MatrixView var_view(thread_scratchpad + scratch_ptr, op.rows, op.cols,
                        numFaces, op.location);
    var_view.fill(0.0);
    for (int r = 0; r < op.rows; ++r) {
      for (int c = 0; c < op.cols; ++c) {
        // If CellCenter, target equation row is 0.
        int target_eq = (op.location == FVMLocation::CellCenter) ? 0 : numFaces;
        var_view.cellEquations(r, c).getEquation(target_eq).self() = 1.0;
      }
    }
    scratch_ptr += var_view.requiredAllocationSize();
  }

  void handleConstantOrMatrix(const RPNNode &op,
                              const std::vector<double> &global_data) {
    stack[++stack_idx] = {scratch_ptr, op.rows, op.cols, op.location};
    MatrixView const_view(thread_scratchpad + scratch_ptr, op.rows, op.cols,
                          numFaces, op.location);
    assert(op.location == FVMLocation::CellCenter);
    const_view.fill(0);
    for (int idx = 0; idx < op.rows * op.cols; ++idx) {
      const_view.cellEquations(idx / op.cols, idx % op.cols)
          .getEquation(0)
          .constant() = global_data[op.data_index + idx];
    }

    scratch_ptr += const_view.requiredAllocationSize();
  }

  void handleGrad(const RPNNode &op) {
    StackDescriptor right = stack[stack_idx--];
    assert(op.cols == Dim && op.rows == right.rows);
    assert(right.location == FVMLocation::CellCenter);
    assert(op.location == FVMLocation::FaceCenter);
    stack[++stack_idx] = {scratch_ptr, op.rows, op.cols, op.location};

    MatrixView cell_view(thread_scratchpad + right.offset, right.rows,
                         right.cols, numFaces, right.location);

    MatrixView grad_view(thread_scratchpad + scratch_ptr, op.rows, op.cols,
                         numFaces, op.location);
    grad_view.fill(0.0);

    Coord bary(mesh.cellBarycenters()[cellId]);

    for (int curFace = 0; curFace < numFaces; ++curFace) {
      FaceId faceId = mesh.topology.getCellFaces(cellId)[curFace];
      Coord normalVec = mesh.faceNormal(cellId, faceId).normalized();
      assert(mesh.geometry.dimension == Dimension::one);
      double normal = normalVec.x();

      bool isBoundary = mesh.topology.isBoundaryFace(faceId);
      double distance;
      if (isBoundary) {
        distance = Coord(mesh.faceBarycenters()[faceId]).distance(bary);
      } else {
        CellId neighbourCellId =
            mesh.topology.getCellNeighbour(cellId, curFace);
        Coord otherBary(mesh.cellBarycenters()[neighbourCellId]);
        distance = otherBary.distance(bary);
      }

      // we approximate the gradient as
      // normal . (u_neighbour - u_cell) / distance
      for (int r = 0; r < op.rows; ++r) {
        for (int c = 0; c < op.cols; ++c) {
          EquationsMatrix grad_mat =
              grad_view.cellEquations(r, c); // FaceCenter
          EquationsMatrix cell_mat =
              cell_view.cellEquations(r, c); // CellCenter

          Equation eq_grad = grad_mat.getEquation(curFace);
          Equation eq_cell = cell_mat.getEquation(0);

          eq_grad.self() = -normal * eq_cell.self() / distance;
          eq_grad.constant() = normal * eq_cell.constant() / distance;
          if (isBoundary)
            eq_grad.constant() += 0; // add dirichlet here
          else
            eq_grad.neighbor(curFace) = normal * eq_cell.self() / distance;
        }
      }
    }

    if (debug) {
      std::cout << "--- Debug: Gradient Operator ---\n";
      std::cout << "CellCenter Input:\n";
      printLocalSystem(cell_view);
      std::cout << "FaceCenter Output:\n";
      printLocalSystem(grad_view);
    }

    scratch_ptr += grad_view.requiredAllocationSize();
  }

  void handleDiv(const RPNNode &op) {
    StackDescriptor right = stack[stack_idx--]; // Pops FaceCenter argument
    assert(op.cols == Dim && op.rows == right.rows);
    assert(right.location == FVMLocation::FaceCenter);
    assert(op.location == FVMLocation::CellCenter);
    const MatrixView faces_view(thread_scratchpad + right.offset, right.rows,
                                right.cols, numFaces, right.location);

    stack[++stack_idx] = {scratch_ptr, op.rows, op.cols, op.location};
    MatrixView cell_view(thread_scratchpad + scratch_ptr, op.rows, op.cols,
                         numFaces, op.location);
    cell_view.fill(0.0);

    double area = mesh.cellVolumes()[cellId];

    // divergence is approximated as
    // sum(normal * u_face) / area
    for (int r = 0; r < op.rows; ++r) {
      for (int c = 0; c < op.cols; ++c) {
        const EquationsMatrix face_mat =
            faces_view.cellEquations(r, c);                      // FaceCenter
        EquationsMatrix out_mat = cell_view.cellEquations(r, c); // CellCenter
        Equation eq_out = out_mat.getEquation(0);
        for (int curFace = 0; curFace < numFaces; ++curFace) {
          const Equation eq_face = face_mat.getEquation(curFace);

          FaceId faceId = mesh.topology.getCellFaces(cellId)[curFace];
          Coord normalVec = mesh.faceNormal(cellId, faceId).normalized();
          assert(mesh.geometry.dimension == Dimension::one);
          double normal = normalVec.x();

          for (int comp = 0; comp < eq_out.size(); ++comp) {
            eq_out[comp] += normal * eq_face[comp];
          }
        }
        for (int comp = 0; comp < eq_out.size(); ++comp) {
          eq_out[comp] /= area;
        }
      }
    }

    if (debug) {
      std::cout << "--- Debug: Divergence Operator ---\n";
      std::cout << "FaceCenter Input:\n";
      printLocalSystem(faces_view);
      std::cout << "CellCenter Output:\n";
      printLocalSystem(cell_view);
    }

    scratch_ptr += cell_view.requiredAllocationSize();
  }

  void handleBinaryOperation(const RPNNode &op) {
    bool is_binary = (op.type == OpType::Add || op.type == OpType::Sub ||
                      op.type == OpType::Multiply || op.type == OpType::Dot);
    StackDescriptor right = stack[stack_idx--];
    StackDescriptor left = (is_binary)
                               ? stack[stack_idx--]
                               : StackDescriptor{0, 0, 0, FVMLocation::Unknown};
    stack[++stack_idx] = {scratch_ptr, op.rows, op.cols, op.location};

    MatrixView left_view(thread_scratchpad + left.offset, left.rows, left.cols,
                         numFaces, left.location);
    MatrixView right_view(thread_scratchpad + right.offset, right.rows,
                          right.cols, numFaces, right.location);
    MatrixView res_view(thread_scratchpad + scratch_ptr, op.rows, op.cols,
                        numFaces, op.location);
    assert(!res_view.overlapsWith(left_view));
    assert(!res_view.overlapsWith(right_view));

    apply(op, left_view, right_view, res_view);
    if (debug) {
      std::cout << "--- Debug: Binary Operation " << op.type << " ---\n";
      std::cout << "Left Input:\n";
      printLocalSystem(left_view);
      std::cout << "Right Input:\n";
      printLocalSystem(right_view);
      std::cout << "Result Output:\n";
      printLocalSystem(res_view);
    }

    scratch_ptr += res_view.requiredAllocationSize();
  }

  void apply(const RPNNode &op, const MatrixView &left, const MatrixView &right,
             MatrixView &res) {
    switch (op.type) {
    case OpType::Add:
      assert(res.requiredAllocationSize() == left.requiredAllocationSize());
      assert(res.requiredAllocationSize() == right.requiredAllocationSize());
      for (size_t i = 0; i < res.requiredAllocationSize(); ++i) {
        res.data()[i] = left.data()[i] + right.data()[i];
      }
      break;
    case OpType::Sub:
      assert(res.requiredAllocationSize() == left.requiredAllocationSize());
      assert(res.requiredAllocationSize() == right.requiredAllocationSize());
      for (size_t i = 0; i < res.requiredAllocationSize(); ++i) {
        res.data()[i] = left.data()[i] - right.data()[i];
      }
      break;
    case OpType::Multiply:
      res.fill(0.0);
      for (int eq_id = 0; eq_id < left.getEquationsPerMatrix(); eq_id++) {
        if (left.getRows() == 1 && left.getCols() == 1) {
          auto left_eq = left.cellEquations(0, 0).getEquation(eq_id);
          for (int i = 0; i < right.getRows(); i++) {
            for (int j = 0; j < right.getCols(); j++) {
              auto res_eq = res.cellEquations(i, j).getEquation(eq_id);
              right.cellEquations(i, j).getEquation(eq_id).multiplyContribute(
                  left_eq, res_eq);
            }
          }
        } else {
          assert(left.getCols() == right.getRows());
          for (int i = 0; i < res.getRows(); ++i) {
            for (int j = 0; j < res.getCols(); ++j) {
              auto res_eq = res.cellEquations(i, j).getEquation(eq_id);
              for (int k = 0; k < left.getCols(); ++k) {
                auto l_eq = left.cellEquations(i, k).getEquation(eq_id);
                auto r_eq = right.cellEquations(k, j).getEquation(eq_id);
                l_eq.multiplyContribute(r_eq, res_eq);
              }
            }
          }
        }
      }
      break;
    case OpType::Dot: {
      assert(left.getCols() == right.getRows());
      assert(left.getRows() == right.getCols());
      assert(left.spatialSize() == right.spatialSize());
      res.fill(0.0);
      EquationsMatrix res_mat = res.cellEquations(0, 0);
      for (int i = 0; i < left.spatialSize(); ++i) {
        EquationsMatrix l_mat =
            left.cellEquations(i / left.getCols(), i % left.getCols());
        EquationsMatrix r_mat =
            right.cellEquations(i / left.getCols(), i % left.getCols());
        for (int e = 0; e < res_mat.getTotalEquations(); ++e) {
          Equation e_res = res_mat.getEquation(e);
          Equation e_l = l_mat.getEquation(e);
          Equation e_r = r_mat.getEquation(e);
          for (int comp = 0; comp < e_res.size(); ++comp) {
            e_res[comp] += e_l[comp] * e_r[comp];
          }
        }
      }
      break;
    }
    default:
      std::cerr << "Unsupported operation in apply(): " << op.type << "\n";
      assert(false && "Unsupported operation in apply()");
    }
  }

  MatrixView getFinalView() {
    auto &s = stack[stack_idx];
    return MatrixView(thread_scratchpad + s.offset, s.rows, s.cols, numFaces,
                      s.location);
  }
};
