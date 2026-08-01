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

  EquationMatrixSet matSet = topMatSet();
  assert(matSet.cols() == op.cols && matSet.rows() == op.rows);
  assert(matSet.size() == itemAmount(op.location));
  assert(matSet.amountCoeffs() == 1);
  if (debug) {
    std::cout << "--- Debug: Function " << op.type << " ---\n";
    std::cout << "Input:\n";
    std::cout << matSet;
  }
  for (size_t matId = 0; matId < matSet.size(); matId++) {
    auto mat = matSet[matId];
    for (size_t r = 0; r < mat.rows(); ++r) {
      for (size_t c = 0; c < mat.cols(); ++c) {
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
    std::cout << "Output:\n";
    std::cout << topMatSet();
  }
}

EquationMatrixSet LocalAssembler::pushMatSet(const RPNNode &op,
                                             size_t amountCoeffs) {
  stack[++stack_idx] = {scratch_ptr, op.rows, op.cols, amountCoeffs,
                        itemAmount(op.location)};
  EquationMatrixSet matSet = stack[stack_idx].getMat(thread_scratchpad);
  scratch_ptr += matSet.requiredAllocationSize();
  return matSet;
}

EquationMatrixSet LocalAssembler::topMatSet() {
  return stack[stack_idx].getMat(thread_scratchpad);
}
EquationMatrixSet LocalAssembler::popMatSet() {
  EquationMatrixSet matSet = stack[stack_idx].getMat(thread_scratchpad);
  stack_idx--;
  return matSet;
}

void LocalAssembler::handleUnkown(const RPNNode &op) {
  EquationMatrixSet matSet = pushMatSet(op, coeffAmount(op.location));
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
  EquationMatrixSet matSet = pushMatSet(op, 1);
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
}

void LocalAssembler::handleConstantOrMatrix(
    const RPNNode &op, const std::vector<double> &global_data) {
  EquationMatrixSet matSet = pushMatSet(op, 1);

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
}

void LocalAssembler::handleGrad(const RPNNode &op) {
  EquationMatrixSet cellMatSet = popMatSet(); // CellCenter
  size_t amountCoeffs =
      std::max(cellMatSet.amountCoeffs(), coeffAmount(op.location));
  EquationMatrixSet gradMatSet = pushMatSet(op, amountCoeffs); // FaceCenter

  assert(op.cols == dim && op.rows == cellMatSet.rows());
  assert(cellMatSet.cols() == 1 && cellMatSet.rows() == op.rows);
  assert(cellMatSet.size() == itemAmount(FVMLocation::CellCenter));
  assert(op.location == FVMLocation::FaceCenter);

  EquationMatrix cellMat = cellMatSet[0]; // CellCenter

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
}

void LocalAssembler::handleDiv(const RPNNode &op) {

  EquationMatrixSet facesMatSet = popMatSet();
  EquationMatrixSet cellMatSet = pushMatSet(op, facesMatSet.amountCoeffs());
  assert(facesMatSet.cols() == dim && facesMatSet.rows() == op.rows);
  assert(facesMatSet.size() == itemAmount(FVMLocation::FaceCenter));
  assert(op.cols == 1);
  assert(op.location == FVMLocation::CellCenter);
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
    std::cout << facesMatSet;
  }
}

void LocalAssembler::handleBinaryOperation(const RPNNode &op) {

  bool is_binary = (op.type == OpType::Add || op.type == OpType::Sub ||
                    op.type == OpType::Multiply || op.type == OpType::Dot);

  EquationMatrixSet rightMatSet = popMatSet();
  EquationMatrixSet leftMatSet = is_binary ? popMatSet() : topMatSet();
  size_t amountCoeffs =
      std::max(leftMatSet.amountCoeffs(), rightMatSet.amountCoeffs());
  EquationMatrixSet resMatSet = pushMatSet(op, amountCoeffs);

  if (debug) {
    std::cout << "--- Debug: Binary Operation " << op.type << " ---\n";
    std::cout << "Left Input:\n";
    std::cout << leftMatSet;
    std::cout << "Right Input:\n";
    std::cout << rightMatSet;
  }

  assert(!resMatSet.overlapsWith(leftMatSet));
  assert(!resMatSet.overlapsWith(rightMatSet));

  apply(op, leftMatSet, rightMatSet, resMatSet);
  if (debug) {
    std::cout << "Result Output:\n";
    std::cout << resMatSet;
  }
}

void LocalAssembler::apply(const RPNNode &op, const EquationMatrixSet &left,
                           const EquationMatrixSet &right,
                           EquationMatrixSet &res) {
  assert(res.size() >= right.size() && res.size() >= left.size());
  switch (op.type) {
  case OpType::Add:
  case OpType::Sub: {
    assert(left.size() == right.size() && res.size() == left.size());
    assert(left.rows() == right.rows() && res.rows() == left.rows());
    assert(left.cols() == right.cols() && res.cols() == left.cols());
    assert(left.rows() == right.rows() && res.rows() == left.rows());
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
    if (left.rows() == 1 && left.cols() == 1) {
      for (size_t i = 0; i < res.size(); i++) {
        double factor = left[i](0, 0).constant();
        auto resMat = res[i];
        right[i].copy(resMat);
        resMat *= factor;
      }
    } else {
      assert(left.amountCoeffs() == 1 || right.amountCoeffs() == 1);
      assert(left.cols() == right.rows());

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
  } break;
  default:
    std::cerr << "Unsupported operation in apply(): " << op.type << "\n";
    assert(false && "Unsupported operation in apply()");
  }
}

EquationMatrixSet LocalAssembler::getFinalView() {
  assert(stack_idx == 0);
  return topMatSet();
}
