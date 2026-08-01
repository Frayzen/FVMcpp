#include "local_assembler.hpp"
#include "mesh/coord.hpp"
#include "pde/rpn_node.hpp"

size_t LocalAssembler::itemAmount(FVMLocation location) {
  // Always assume cell centered for now
  // TODO: change to not cell centered
  if (location == FVMLocation::CellCenter)
    return 1;
  if (location == FVMLocation::FaceCenter)
    return mesh.topology.getCellFaces(cellId).size;
  assert("Unsupported location");
  return 0;
}

size_t LocalAssembler::coeffAmount(FVMLocation location) {
  // Always assume cell centered for now
  // TODO: change to not cell centered
  if (location == FVMLocation::CellCenter)
    return 2;
  if (location == FVMLocation::FaceCenter)
    return mesh.topology.getCellFaces(cellId).size + 2;
  assert("Unsupported location");
  return 0;
}

void LocalAssembler::handleFunction(const RPNNode &op) {
  StackDescriptor right = stack[stack_idx];
  assert(right.cols == op.cols && right.rows == op.rows);
  assert(right.matrixAmount == itemAmount(op.location));
  assert(right.amountCoeffs == 1);

  EquationMatrixSet matSet = right.getMat(thread_scratchpad);
  if (debug) {
    std::cout << "--- Debug: Function " << op.type << " ---\n";
    std::cout << "Input:\n";
    std::cout << matSet;
  }
  for (size_t matId = 0; matId < matSet.size(); matId++) {
    auto mat = matSet[matId];
    for (size_t r = 0; r < right.rows; ++r) {
      for (size_t c = 0; c < right.cols; ++c) {
        Equation eq = mat(r, c);
        switch (op.type) {
#define X(Name, Fun)                                                           \
  case OpType::Name:                                                           \
    eq.constant() = Fun(eq.constant());                                        \
    break;
          FunctionList
#undef X
              default :

              std::cerr
              << "Unsupported operation in handleFunction(): "
              << op.type
              << "\n";
          assert(false && "Unsupported operation in handleFunction()");
        }
      }
    }
  }
  if (debug) {
    StackDescriptor out = stack[stack_idx];
    std::cout << "Output:\n";
    std::cout << out.getMat(thread_scratchpad);
  }
}

void LocalAssembler::handleUnkown(const RPNNode &op) {
  stack[++stack_idx] = {scratch_ptr, op.rows, op.cols, coeffAmount(op.location),
                        itemAmount(op.location)};
  EquationMatrixSet matSet = stack[stack_idx].getMat(thread_scratchpad);
  for (size_t matId = 0; matId < matSet.size(); matId++) {
    auto mat = matSet[matId];
    for (size_t r = 0; r < op.rows; ++r) {
      for (size_t c = 0; c < op.cols; ++c) {
        Equation eq = mat(r, c);
        eq.fill(0.0);
        // TODO adapt to non cell centered
        if (op.location == FVMLocation::CellCenter)
          eq.self() = 1.0;
        else if (op.location == FVMLocation::FaceCenter)
          eq.neighbor(matId) = 1.0f;
      }
    }
  }

  if (debug) {
    std::cout << "--- Debug: Unknown ---\n";
    std::cout << "Output:\n";
    std::cout << matSet;
  }

  scratch_ptr += matSet.requiredAllocationSize();
}

Coord LocalAssembler::getItemCoord(FVMLocation location, size_t itemId) {
  // Always assume cell centered for now
  // TODO: change to not cell centered
  switch (location) {
  case FVMLocation::CellCenter:
    assert(itemId < 1);
    return mesh.cellBarycenters()[cellId];
  case FVMLocation::FaceCenter: {
    auto faces = mesh.topology.getCellFaces(cellId);
    assert(itemId < faces.size);
    return mesh.faceBarycenters()[faces[itemId]];
  }
  case FVMLocation::Unknown:
    std::cerr << "Unsupported operation in getItemCoord(): " << location
              << "\n";
    assert(false && "Unsupported operation in handleSpaceVar()");
    return Coord(3);
  }
  std::cerr << "Unsupported operation in getItemCoord(): " << location << "\n";
  assert(false && "Unsupported operation in handleSpaceVar()");
  return Coord(3);
}

void LocalAssembler::handleSpaceVar(const RPNNode &op) {
  assert(op.cols == 1);
  stack[++stack_idx] = {scratch_ptr, op.rows, 1, 1, itemAmount(op.location)};
  EquationMatrixSet matSet = stack[stack_idx].getMat(thread_scratchpad);
  for (size_t matId = 0; matId < matSet.size(); matId++) {
    EquationMatrix mat = matSet[matId];
    Coord coord = getItemCoord(op.location, matId);
    if (op.type == OpType::SpaceVector) {
      for (size_t i = 0; i < op.rows; ++i) {
        Equation eq = mat(i, 0);
        eq.constant() = coord[i];
      }
    } else if (op.type == OpType::SpaceVarX)
      mat(0, 0).constant() = coord[0];
    else if (op.type == OpType::SpaceVarY)
      mat(0, 0).constant() = coord[1];
    else if (op.type == OpType::SpaceVarZ)
      mat(0, 0).constant() = coord[2];
    else {
      std::cerr << "Unsupported operation in handleSpaceVar(): " << op.type
                << "\n";
      assert(false && "Unsupported operation in handleSpaceVar()");
    }
  }
  scratch_ptr += matSet.requiredAllocationSize();
}

void LocalAssembler::handleConstantOrMatrix(
    const RPNNode &op, const std::vector<double> &global_data) {
  stack[++stack_idx] = {scratch_ptr, op.rows, op.cols, 1,
                        itemAmount(op.location)};
  EquationMatrixSet matSet = stack[stack_idx].getMat(thread_scratchpad);

  for (size_t matId = 0; matId < matSet.size(); matId++) {
    auto mat = matSet[matId];
    for (size_t r = 0; r < op.rows; ++r) {
      for (size_t c = 0; c < op.cols; ++c) {
        Equation eq = mat(r, c);
        size_t id = r * op.cols + c;
        eq.constant() = global_data[op.data_index + id];
      }
    }
  }

  if (debug) {
    std::cout << "--- Debug: Constant ---\n";
    std::cout << "Output:\n";
    std::cout << matSet;
  }
  scratch_ptr += matSet.requiredAllocationSize();
}

void LocalAssembler::handleGrad(const RPNNode &op) {
  StackDescriptor right = stack[stack_idx--];
  assert(op.cols == dim && op.rows == right.rows);
  assert(right.cols == 1 && right.rows == op.rows);
  assert(right.matrixAmount == itemAmount(FVMLocation::CellCenter));
  assert(op.location == FVMLocation::FaceCenter);
  stack[++stack_idx] = {scratch_ptr, op.rows, op.cols,
                        coeffAmount(FVMLocation::FaceCenter),
                        itemAmount(FVMLocation::FaceCenter)};
  EquationMatrix cellMat = right.getMat(thread_scratchpad)[0];
  EquationMatrixSet gradMatSet = stack[stack_idx].getMat(thread_scratchpad);

  Coord bary(mesh.cellBarycenters()[cellId]);

  for (size_t curFace = 0; curFace < gradMatSet.size(); ++curFace) {
    auto gradMat = gradMatSet[curFace];
    FaceId faceId = mesh.topology.getCellFaces(cellId)[curFace];
    Coord normalVec = mesh.faceNormal(cellId, faceId).normalized();
    double faceSurface = mesh.faceSurfaces()[faceId];

    bool isBoundary = mesh.topology.isBoundaryFace(faceId);
    double distance;
    if (isBoundary) {
      distance = Coord(mesh.faceBarycenters()[faceId]).distance(bary);
    } else {
      CellId neighbourCellId = mesh.topology.getCellNeighbour(cellId, curFace);
      Coord otherBary(mesh.cellBarycenters()[neighbourCellId]);
      distance = otherBary.distance(bary);
    }
    double ratio = faceSurface / distance;

    for (size_t r = 0; r < op.rows; ++r) {
      for (size_t c = 0; c < op.cols; ++c) {
        Equation gradEq = gradMat(r, c);
        gradEq.fill(0);
      }
    }

    // we approximate the gradient as
    // normal . (u_neighbour - u_cell) / distance
    for (size_t r = 0; r < op.rows; ++r) {
      for (size_t c = 0; c < op.cols; ++c) {
        const Equation cellEq = cellMat(r, 0); // CellCenter
        Equation gradEq = gradMat(r, c);       // FaceCenter

        gradEq.self() += -ratio * normalVec[c] * cellEq.self();
        gradEq.constant() += ratio * normalVec[c] * cellEq.constant();
        if (isBoundary)
          gradEq.constant() += 0; // add dirichlet here
        else
          gradEq.neighbor(curFace) += ratio * normalVec[c] * cellEq.self();
      }
    }
  }

  if (debug) {
    std::cout << "--- Debug: Gradient Operator ---\n";
    std::cout << "CellCenter Input:\n";
    std::cout << cellMat;
    std::cout << "FaceCenter Output:\n";
    std::cout << gradMatSet << "\n";
  }

  scratch_ptr += gradMatSet.requiredAllocationSize();
}

void LocalAssembler::handleDiv(const RPNNode &op) {
  StackDescriptor right = stack[stack_idx--]; // Pops FaceCenter argument
  assert(right.cols == dim && right.rows == op.rows);
  assert(right.matrixAmount == itemAmount(FVMLocation::FaceCenter));
  assert(op.cols == 1);
  assert(op.location == FVMLocation::CellCenter);
  const EquationMatrixSet facesMatSet = right.getMat(thread_scratchpad);

  stack[++stack_idx] = {scratch_ptr, op.rows, op.cols, right.amountCoeffs,
                        itemAmount(FVMLocation::CellCenter)};

  EquationMatrixSet cellMatSet = stack[stack_idx].getMat(thread_scratchpad);
  EquationMatrix cellMat = cellMatSet[0];
  for (size_t r = 0; r < cellMat.rows(); r++)
    for (size_t c = 0; c < cellMat.cols(); c++)
      cellMat(r, c).fill(0);

  double area = mesh.cellVolumes()[cellId];

  // divergence is approximated as
  // sum(normal * u_face) / area

  for (size_t curFace = 0; curFace < facesMatSet.size(); ++curFace) {
    FaceId faceId = mesh.topology.getCellFaces(cellId)[curFace];
    EquationMatrix faceMat = facesMatSet[curFace];
    Coord normalVec = mesh.faceNormal(cellId, faceId).normalized();
    for (size_t r = 0; r < op.rows; ++r) {
      Equation eqOut = cellMat(r, 0);
      for (size_t c = 0; c < dim; c++) {
        const Equation eqFace = faceMat(r, c);
        assert(eqOut.size() == eqFace.size());
        for (size_t i = 0; i < eqOut.size(); i++)
          eqOut[i] += eqFace[i] * normalVec[c];
      }
    }
  }
  for (size_t r = 0; r < op.rows; ++r) {
    Equation eqOut = cellMat(r, 0);
    for (size_t i = 0; i < eqOut.size(); i++)
      eqOut[i] /= area;
  }

  if (debug) {
    std::cout << "--- Debug: Divergence Operator ---\n";
    std::cout << "FaceCenter Input:\n";
    std::cout << facesMatSet;
    std::cout << "CellCenter Output:\n";
    std::cout << cellMatSet;
  }

  scratch_ptr += cellMatSet.requiredAllocationSize();
}

void LocalAssembler::handleBinaryOperation(const RPNNode &op) {

  bool is_binary = (op.type == OpType::Add || op.type == OpType::Sub ||
                    op.type == OpType::Multiply || op.type == OpType::Dot);
  StackDescriptor right = stack[stack_idx--];
  StackDescriptor left = (is_binary) ? stack[stack_idx--] : StackDescriptor{};
  size_t amountCoeffs = std::max(right.amountCoeffs, left.amountCoeffs);
  stack[++stack_idx] = {scratch_ptr, op.rows, op.cols, amountCoeffs,
                        itemAmount(op.location)};

  EquationMatrixSet leftMatSet = left.getMat(thread_scratchpad);
  EquationMatrixSet rightMatSet = right.getMat(thread_scratchpad);
  if (debug) {
    std::cout << "--- Debug: Binary Operation " << op.type << " ---\n";
    std::cout << "Left Input:\n";
    std::cout << leftMatSet;
    std::cout << "Right Input:\n";
    std::cout << rightMatSet;
  }

  EquationMatrixSet resMatSet = stack[stack_idx].getMat(thread_scratchpad);
  assert(!resMatSet.overlapsWith(leftMatSet));
  assert(!resMatSet.overlapsWith(rightMatSet));

  apply(op, leftMatSet, rightMatSet, resMatSet);
  if (debug) {
    std::cout << "Result Output:\n";
    std::cout << resMatSet;
  }

  scratch_ptr += resMatSet.requiredAllocationSize();
}

void LocalAssembler::apply(const RPNNode &op, const EquationMatrixSet &left,
                           const EquationMatrixSet &right,
                           EquationMatrixSet &res) {
  assert(res.size() >= right.size() && res.size() >= left.size());
  switch (op.type) {
  case OpType::Add:
  case OpType::Sub: {
    assert(left.size() == right.size() && res.size() == left.size());
    assert(left.getRows() == right.getRows() &&
           res.getRows() == left.getRows());
    assert(left.getCols() == right.getCols() &&
           res.getCols() == left.getCols());
    assert(left.getRows() == right.getRows() &&
           res.getRows() == left.getRows());
    for (size_t i = 0; i < res.size(); ++i) {
      auto leftMat = left[i];
      auto rightMat = right[i];
      auto resMat = res[i];
      for (size_t r = 0; r < leftMat.rows(); r++) {
        for (size_t c = 0; c < leftMat.cols(); c++) {
          auto resEq = resMat(r, c);
          leftMat(r, c).copy(resEq);
          if (op.type == OpType::Sub)
            resEq -= rightMat(r, c);
          else
            resEq += rightMat(r, c);
        }
      }
    }
  } break;
  case OpType::Multiply:
    assert(left.size() == right.size());
    if (left.getRows() == 1 && left.getCols() == 1) {
      for (size_t i = 0; i < res.size(); i++) {
        double factor = left[i](0, 0).constant();
        auto resMat = res[i];
        right[i].copy(resMat);
        resMat *= factor;
      }
    } else {
      assert(left.amountCoeffs() == 1 || right.amountCoeffs() == 1);

      for (size_t i = 0; i < left.size(); ++i) {
        auto leftMat = left[i];
        auto rightMat = right[i];
        auto resMat = res[i];

        for (size_t r = 0; r < leftMat.rows(); ++r) {
          for (size_t c = 0; c < rightMat.cols(); ++c) {

            auto res_eq = resMat(r, c);
            res_eq.fill(0);

            for (size_t k = 0; k < leftMat.cols(); ++k) {

              auto l_eq = leftMat(r, k);
              auto r_eq = rightMat(k, c);

              if (l_eq.size() == 1) {
                // left is scalar/constant
                res_eq.multiplyContribute(r_eq, l_eq.constant());
              } else {
                // right is scalar/constant
                res_eq.multiplyContribute(l_eq, r_eq.constant());
              }
            }
          }
        }
      }
    }

    break;
  case OpType::Dot: {
    assert(false && "NOT IMPLEMENTED YET");
    // assert(left.getCols() == right.getRows());
    // assert(left.getRows() == right.getCols());
    // assert(left.spatialSize() == right.spatialSize());
    // res.fill(0.0);
    // EquationMatrix res_mat = res.cellEquations(0, 0);
    // for (size_t i = 0; i < left.spatialSize(); ++i) {
    //   EquationMatrix l_mat =
    //       left.cellEquations(i / left.getCols(), i % left.getCols());
    //   EquationMatrix r_mat =
    //       right.cellEquations(i / left.getCols(), i % left.getCols());
    //   for (size_t e = 0; e < res_mat.getTotalEquations(); ++e) {
    //     Equation e_res = res_mat.getEquation(e);
    //     Equation e_l = l_mat.getEquation(e);
    //     Equation e_r = r_mat.getEquation(e);
    //     for (size_t comp = 0; comp < e_res.size(); ++comp) {
    //       e_res[comp] += e_l[comp] * e_r[comp];
    //     }
    //   }
    // }
  } break;
  default:
    std::cerr << "Unsupported operation in apply(): " << op.type << "\n";
    assert(false && "Unsupported operation in apply()");
  }
}

EquationMatrixSet LocalAssembler::getFinalView() {
  assert(stack_idx == 0);
  auto &s = stack[stack_idx];
  return s.getMat(thread_scratchpad);
}
