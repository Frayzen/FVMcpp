#pragma once
#include "matrix/matrix_view.hpp"
#include "mesh.hpp"
#include "rpn_node.hpp"
#include "stack_estimator.hpp"
#include <cassert>
#include <iostream>
#include <vector>

inline void printLocalSystem(size_t cell_id, const MatrixView &final_view) {
  std::cout << "--- Cell [" << cell_id
            << "] Assembled Local Block System ---\n";
  for (int i = 0; i < final_view.getRows(); ++i) {
    for (int j = 0; j < final_view.getCols(); ++j) {
      std::cout << "  Matrix Element (" << i << ", " << j << "):\n";
      EquationsMatrix eq_mat = final_view.cellEquations(i, j);
      for (int e = 0; e < eq_mat.getTotalEquations(); ++e) {
        Equation eq = eq_mat.getEquation(e);
        if (eq_mat.getTotalEquations() == 1) {
          std::cout << "    [Single CellCenter Eq]: ";
        } else {
          std::cout << "    [Eq for Neighbor " << e << "]: ";
        }

        std::cout << "Coeffs: [";
        for (int n = 0; n < final_view.getNumNeighbors(); ++n) {
          std::cout << "n" << n << ":" << eq.neighbor(n) << ", ";
        }
        std::cout << "self:" << eq.self() << ", const:" << eq.constant()
                  << "]\n";
      }
    }
  }
}

template <int Dim> class FVMSolver {
private:
  std::vector<RPNNode> rpn_pipeline;
  Mesh<Dim> grid;
  size_t peak_thread_stack_size;

  static constexpr int NumNeighbors = (Dim == 1) ? 2 : 3;

  bool debug;

  void apply(const RPNNode &op, const MatrixView &left, const MatrixView &right,
             MatrixView &res) {
    switch (op.type) {
    case OpType::Add:
      for (size_t i = 0; i < res.requiredAllocationSize(); ++i)
        res.data()[i] = left.data()[i];
      res.add(right);
      break;
    case OpType::Sub:
      for (size_t i = 0; i < res.requiredAllocationSize(); ++i)
        res.data()[i] = left.data()[i];
      res.sub(right);
      break;
    case OpType::Multiply:
      if (left.getRows() == 1 && left.getCols() == 1) {
        // Left scalar is CellCenter (1 equation row -> index 0)
        double left_scalar = left.cellEquations(0, 0).getEquation(0).constant();
        for (size_t i = 0; i < res.requiredAllocationSize(); ++i)
          res.data()[i] = right.data()[i] * left_scalar;
      } else {
        assert(left.getCols() == right.getRows());
        res.fill(0.0);
        for (int i = 0; i < res.getRows(); ++i) {
          for (int j = 0; j < res.getCols(); ++j) {
            EquationsMatrix res_mat = res.cellEquations(i, j);
            for (int k = 0; k < left.getCols(); ++k) {
              EquationsMatrix l_mat = left.cellEquations(i, k);
              EquationsMatrix r_mat = right.cellEquations(k, j);
              for (int e = 0; e < res_mat.getTotalEquations(); ++e) {
                Equation e_res = res_mat.getEquation(e);
                Equation e_l = l_mat.getEquation(e);
                Equation e_r = r_mat.getEquation(e);
                for (int comp = 0; comp < e_res.size(); ++comp) {
                  e_res[comp] += e_l[comp] * e_r[comp];
                }
              }
            }
          }
        }
      }
      break;
    case OpType::Dot: {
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

public:
  FVMSolver(std::vector<RPNNode> rpn, Mesh<Dim> m)
      : rpn_pipeline(std::move(rpn)), grid(std::move(m)) {
    peak_thread_stack_size = computeMaxTemporaryStorage(rpn_pipeline);
  }

  void solve(const std::vector<double> &global_data) {
    size_t num_cells = grid.numCells();
    // Allocation sizing uses maximum bounding tracks safely
    size_t total_allocation_size = peak_thread_stack_size * num_cells *
                                   (NumNeighbors + 2) * (NumNeighbors + 1);
    std::vector<double> device_scratch_buffer(total_allocation_size, 0.0);

    struct StackDescriptor {
      int offset;
      int rows;
      int cols;
      FVMLocation location;
    };

    for (size_t cell_id = 0; cell_id < num_cells; ++cell_id) {
      debug = (cell_id == 0);
      double *thread_scratchpad =
          &device_scratch_buffer[cell_id * peak_thread_stack_size *
                                 (NumNeighbors + 2) * (NumNeighbors + 1)];
      int scratch_ptr = 0;
      StackDescriptor stack[16];
      int stack_idx = -1;

      for (size_t i = 0; i < rpn_pipeline.size(); ++i) {
        const RPNNode &op = rpn_pipeline[i];

        if (op.type == OpType::Variable) {
          stack[++stack_idx] = {scratch_ptr, op.rows, op.cols, op.location};
          MatrixView var_view(thread_scratchpad + scratch_ptr, op.rows, op.cols,
                              NumNeighbors, op.location);
          var_view.fill(0.0);
          for (int r = 0; r < op.rows; ++r) {
            for (int c = 0; c < op.cols; ++c) {
              // If CellCenter, target equation row is 0.
              int target_eq =
                  (op.location == FVMLocation::CellCenter) ? 0 : NumNeighbors;
              var_view.cellEquations(r, c).getEquation(target_eq).self() = 1.0;
            }
          }
          scratch_ptr += var_view.requiredAllocationSize();
        } else if (op.type == OpType::Constant || op.type == OpType::Matrix) {
          stack[++stack_idx] = {scratch_ptr, op.rows, op.cols, op.location};
          MatrixView const_view(thread_scratchpad + scratch_ptr, op.rows,
                                op.cols, NumNeighbors, op.location);
          for (int idx = 0; idx < op.rows * op.cols; ++idx) {
            int target_eq =
                (op.location == FVMLocation::CellCenter) ? 0 : NumNeighbors;
            const_view.cellEquations(idx / op.cols, idx % op.cols)
                .getEquation(target_eq)
                .constant() = global_data[op.data_index + idx];
          }
          scratch_ptr += const_view.requiredAllocationSize();
        } else if (op.type == OpType::Grad) {
          StackDescriptor right = stack[stack_idx--];
          assert(op.rows == Dim && op.cols == right.cols);
          assert(right.location == FVMLocation::CellCenter);
          assert(op.location == FVMLocation::FaceCenter);
          stack[++stack_idx] = {scratch_ptr, op.rows, op.cols, op.location};

          MatrixView cell_view(thread_scratchpad + right.offset, right.rows,
                               right.cols, NumNeighbors, right.location);

          MatrixView grad_view(thread_scratchpad + scratch_ptr, op.rows,
                               op.cols, NumNeighbors, op.location);
          grad_view.fill(0.0);
          double distance = 1.0;

          for (int face_idx = 0; face_idx < NumNeighbors; ++face_idx) {
            double normal = (face_idx % 2 == 0) ? -1.0 : 1.0;

            // we approximate the gradient as
            // normal . (u_neighbour - u_cell) / distance
            for (int r = 0; r < op.rows; ++r) {
              for (int c = 0; c < op.cols; ++c) {
                EquationsMatrix grad_mat =
                    grad_view.cellEquations(r, c); // FaceCenter
                EquationsMatrix cell_mat =
                    cell_view.cellEquations(r, c); // CellCenter

                Equation eq_grad = grad_mat.getEquation(face_idx);
                Equation eq_cell = cell_mat.getEquation(0);

                eq_grad.self() = -normal * eq_cell.self() / distance;
                eq_grad.constant() = normal * eq_cell.constant() / distance;
                eq_grad.neighbor(face_idx) = normal * eq_cell.self() / distance;
              }
            }
          }
          if (debug) {
            std::cout << "--- Debug: Gradient Operator ---\n";
            std::cout << "CellCenter Input:\n";
            printLocalSystem(cell_id, cell_view);
            std::cout << "FaceCenter Output:\n";
            printLocalSystem(cell_id, grad_view);
            std::cout << "POINTER " << grad_view.data() << "\n";
          }

          scratch_ptr += grad_view.requiredAllocationSize();
        } else if (op.type == OpType::Div) {
          StackDescriptor right =
              stack[stack_idx--]; // Pops FaceCenter argument
          assert(op.cols == Dim && op.rows == right.rows);
          assert(right.location == FVMLocation::FaceCenter);
          assert(op.location == FVMLocation::CellCenter);
          const MatrixView faces_view(thread_scratchpad + right.offset,
                                      right.rows, right.cols, NumNeighbors,
                                      right.location);

          stack[++stack_idx] = {scratch_ptr, op.rows, op.cols, op.location};
          MatrixView cell_view(thread_scratchpad + scratch_ptr, op.rows,
                               op.cols, NumNeighbors, op.location);
          cell_view.fill(0.0);

          double area = 1.0;

          // divergence is approximated as
          // sum(normal * u_face) / area
          for (int r = 0; r < op.rows; ++r) {
            for (int c = 0; c < op.cols; ++c) {
              const EquationsMatrix face_mat =
                  faces_view.cellEquations(r, c); // FaceCenter
              EquationsMatrix out_mat =
                  cell_view.cellEquations(r, c); // CellCenter
              Equation eq_out = out_mat.getEquation(0);
              for (int face_idx = 0; face_idx < NumNeighbors; ++face_idx) {
                const Equation eq_face = face_mat.getEquation(face_idx);
                double normal = (face_idx % 2 == 0) ? -1.0 : 1.0;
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
            printLocalSystem(cell_id, faces_view);
            std::cout << "CellCenter Output:\n";
            printLocalSystem(cell_id, cell_view);
          }

          scratch_ptr += cell_view.requiredAllocationSize();
        } else {
          bool is_binary =
              (op.type == OpType::Add || op.type == OpType::Sub ||
               op.type == OpType::Multiply || op.type == OpType::Dot);
          StackDescriptor right = stack[stack_idx--];
          StackDescriptor left =
              (is_binary) ? stack[stack_idx--]
                          : StackDescriptor{0, 0, 0, FVMLocation::Unknown};

          scratch_ptr = (is_binary) ? left.offset : right.offset;
          stack[++stack_idx] = {scratch_ptr, op.rows, op.cols, op.location};

          MatrixView left_view(thread_scratchpad + left.offset, left.rows,
                               left.cols, NumNeighbors, left.location);
          MatrixView right_view(thread_scratchpad + right.offset, right.rows,
                                right.cols, NumNeighbors, right.location);
          MatrixView res_view(thread_scratchpad + scratch_ptr, op.rows, op.cols,
                              NumNeighbors, op.location);

          apply(op, left_view, right_view, res_view);
          scratch_ptr += res_view.requiredAllocationSize();
        }
      }
      MatrixView final_view(thread_scratchpad, stack[stack_idx].rows,
                            stack[stack_idx].cols, NumNeighbors,
                            stack[stack_idx].location);
      printLocalSystem(cell_id, final_view);
    }
  }
};
